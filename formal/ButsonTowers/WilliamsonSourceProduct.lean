import ButsonTowers.WilliamsonProductSupports
import ButsonTowers.WilliamsonProductRight

namespace ButsonTowers.WilliamsonProduct
open scoped Kronecker
variable {ι κ : Type} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]

/-- The symmetric Williamson-type product of two given quadruples. The output
uses the same source structure and can be supplied to the product again. -/
def combine (A : Quad ι) (B : Quad κ) : Quad ((Fin 2 × ι) × κ) where
  val j := ∑i, blocks A i ⊗ₖ pattern B i j
  signs j := tensor_substitute_flat (blocks A) (fun i => pattern B i j)
    (blocks_partition A) (fun i => (rightBlocks B).signs i j)
  symmetric j := by simp only [Matrix.transpose_sum,transpose_tensor,blocks_symmetric,pattern_symmetric]
  commute i j := by
    simp only [Matrix.sum_mul,Matrix.mul_sum,← Matrix.mul_kronecker_mul]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro k _
    apply Finset.sum_congr rfl
    intro l _
    have eq := (rightBlocks B).commute k i l j
    change pattern B k i*pattern B l j = pattern B l j*pattern B k i at eq
    rw [eq,blocks_commute A k l]
  norm := by
    have h := PeriodicBlockSubstitution.combined_norm (blocks A) (rightBlocks B) _ (blocks_norm A)
    simpa [rightBlocks,Fintype.card_prod,mul_comm,mul_assoc,mul_left_comm] using h

end ButsonTowers.WilliamsonProduct
