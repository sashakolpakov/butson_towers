import ButsonTowers.OrthogonalSubstitution
import ButsonTowers.Existence
import ButsonTowers.PairedBlocks
import ButsonTowers.PairedCoefficientData
import Mathlib.Tactic.NormNum

/-! The order-20 signed coefficient table from the paired-design appendix.
The literal table uses the manuscript's row and column pair permutations
already applied. Its Gram, signed partition and 100 pair conditions are
independently checked in the kernel. -/

namespace ButsonTowers.PairedDesign

open scoped BigOperators Kronecker
def coeff (k : Fin 4) : Matrix Outer Outer ℚ := fun r c => (coeffInt k r c : ℚ)

private theorem agrees (k : Fin 4) : coeff k = PairedSource.family k := by
  ext r c
  exact (checked_source k r c).trans (PairedSource.family_apply k r c).symm

theorem coefficient_self (i : Fin 4) :
    coeff i * (coeff i).transpose = (5 : ℚ) • (1 : Matrix Outer Outer ℚ) := by
  rw [agrees, PairedSource.self_gram]

theorem coefficient_cross (i j : Fin 4) (h : i ≠ j) :
    coeff i * (coeff j).transpose + coeff j * (coeff i).transpose = 0 := by
  rw [agrees i, agrees j, PairedSource.cross_gram _ _ h]

theorem coefficient_partition : SignedPartition coeff := by
  intro r c
  obtain ⟨k,h,h'⟩ := checked_partition r c
  refine ⟨k, ?_, ?_⟩
  · rcases h with h | h <;> simp [coeff, h]
  · intro j hj
    simp [coeff, h' j hj]

variable {κ : Type*} [Fintype κ] [DecidableEq κ]

private def regroup : ((Fin 10 × κ) × Fin 2) ≃ (Outer × κ) where
  toFun x := ((x.1.1,x.2),x.1.2)
  invFun x := ((x.1.1,x.2),x.1.2)
  left_inv _ := rfl
  right_inv _ := rfl

def pairedMatrix (A : Fin 4 → Matrix κ κ ℚ) :=
  (tensorSubstitute coeff A).submatrix regroup regroup

private theorem sign_choice {v : ℚ} (h : v=1 ∨ v= -1) :
    ∃ b, v = (bitSign b : ℚ) := by
  rcases h with h | h
  · exact ⟨false, by simp [h, bitSign]⟩
  · exact ⟨true, by simp [h, bitSign]⟩

theorem substituted_paired [Nonempty κ] (A : Fin 4 → Matrix κ κ ℚ)
    (hA : AmicableQuad A (4 * (Fintype.card κ : ℚ))) (heq : A 0 = A 1) :
    Paired (pairedMatrix A) := by
  constructor
  · apply hadamard_reindex
    apply tensor_substitute_hadamard coeff A 5 _ coefficient_self coefficient_cross
      coefficient_partition hA
    simp [Fintype.card_prod]
    ring
  · intro ⟨r,u⟩ ⟨c,v⟩
    obtain ⟨x,hx⟩ := sign_choice (hA.1 0 u v)
    obtain ⟨y,hy⟩ := sign_choice (hA.1 2 u v)
    obtain ⟨z,hz⟩ := sign_choice (hA.1 3 u v)
    have hentry (e f : Fin 2) :
        pairedMatrix A ((r,u),e) ((c,v),f) = (tileEntry x y z (r,e) (c,f) : ℚ) := by
      change (∑ k : Fin 4, coeff k ⊗ₖ A k) ((r,e),u) ((c,f),v) = _
      simp only [Matrix.sum_apply, Matrix.kronecker_apply, coeff, tileEntry,
        Int.cast_sum, Int.cast_mul]
      apply Finset.sum_congr rfl
      intro k _
      fin_cases k <;> simp [← heq, hx, hy, hz]
    simp only [hentry]
    exact_mod_cast checked_tiles r c x y z

end ButsonTowers.PairedDesign
