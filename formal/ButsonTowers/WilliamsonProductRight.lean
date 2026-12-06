import ButsonTowers.WilliamsonProductData
import ButsonTowers.PeriodicBlockSubstitution

namespace ButsonTowers.WilliamsonProduct
open PeriodicBlockSubstitution
variable {κ : Type} [Fintype κ] [DecidableEq κ]

/-- Read down each column to obtain one of the four substitution formulas. -/
def pattern (A : Quad κ) := !![
  A.val 0, -A.val 1, -A.val 2, -A.val 3;
  A.val 1, A.val 0, -A.val 3, A.val 2;
  A.val 2, A.val 3, A.val 0, -A.val 1;
  A.val 3, -A.val 2, A.val 1, A.val 0]

private theorem entry (A : Quad κ) (i j : Fin 4) :
    ∃ k,pattern A i j=A.val k ∨ pattern A i j= -A.val k := by
  fin_cases i <;> fin_cases j <;> first | exact ⟨_,Or.inl rfl⟩ | exact ⟨_,Or.inr rfl⟩

theorem pattern_symmetric (A : Quad κ) (i j : Fin 4) : (pattern A i j).transpose=pattern A i j := by
  obtain ⟨k,h|h⟩ := entry A i j <;> simp only [h,Matrix.transpose_neg,A.symmetric]

private theorem pattern_gram (A : Quad κ) (k l : Fin 4) :
    ∑ j, pattern A k j*(pattern A l j).transpose =
      if k=l then (4*(Fintype.card κ:ℚ)) • 1 else 0 := by
  have hn := A.norm
  simp [Fin.sum_univ_succ,A.symmetric] at hn
  fin_cases k <;> fin_cases l <;>
    simp [Fin.sum_univ_succ,pattern,A.symmetric,← hn,
      A.commute 1 0,A.commute 2 0,A.commute 3 0,A.commute 2 1,A.commute 3 1,A.commute 3 2] <;> abel

def rightBlocks (A : Quad κ) : Blocks κ where
  N := pattern A
  r := id
  involution := fun _ => rfl
  signs i j := by
    obtain ⟨k,h|h⟩ := entry A i j
    · rw [h]; exact A.signs k
    · intro a b; rcases A.signs k a b with e|e <;> simp [h,e]
  gram := pattern_gram A
  commute i j k l := by
    rcases entry A i j with ⟨e,h|h⟩ <;> rcases entry A k l with ⟨f,g|g⟩ <;>
      simp only [h,g,neg_mul,mul_neg,neg_neg,A.commute e f]
  transposeCommute i j k l := by
    rw [pattern_symmetric]
    rcases entry A i j with ⟨e,h|h⟩ <;> rcases entry A k l with ⟨f,g|g⟩ <;>
      simp only [h,g,neg_mul,mul_neg,neg_neg,A.commute e f]
  reverse i j := by
    have h : reversal (@id κ) = (1:Matrix κ κ ℚ) := by ext x y; simp [reversal,Matrix.one_apply,eq_comm]
    rw [h,Matrix.one_mul,Matrix.mul_one,pattern_symmetric]

end ButsonTowers.WilliamsonProduct
