import ButsonTowers.WilliamsonProductData
import Mathlib.Tactic

namespace ButsonTowers.WilliamsonProduct
open scoped Kronecker
variable {ι : Type} [Fintype ι] [DecidableEq ι]

private def flip : Matrix (Fin 2) (Fin 2) ℚ := !![0,1;1,0]
private def outer : Fin 4 → Matrix (Fin 2) (Fin 2) ℚ := ![1,1,flip,flip]
private theorem orth : ∀i,outer i*(outer i).transpose=1 := by decide +kernel
private theorem outer_sym : ∀i,(outer i).transpose=outer i := by decide +kernel
private theorem outer_comm : ∀i j,outer i*outer j=outer j*outer i := by decide +kernel

private def mix (A : Quad ι) : Fin 4 → Matrix ι ι ℚ :=
  ![A.val 0+A.val 1,A.val 0-A.val 1,A.val 2+A.val 3,A.val 2-A.val 3]
private def half (A : Quad ι) (i : Fin 4) := (1/2:ℚ) • mix A i

def blocks (A : Quad ι) (i : Fin 4) := outer i ⊗ₖ half A i

private theorem half_sym (A : Quad ι) (i : Fin 4) : (half A i).transpose=half A i := by
  fin_cases i <;> simp [half,mix,A.symmetric]

theorem blocks_symmetric (A : Quad ι) (i : Fin 4) : (blocks A i).transpose=blocks A i := by
  rw [blocks,transpose_tensor,half_sym,outer_sym]

private theorem half_comm (A : Quad ι) (i j : Fin 4) : half A i*half A j=half A j*half A i := by
  have h (i j) : Commute (A.val i) (A.val j) := A.commute i j
  have m (i j) : Commute (mix A i) (A.val j) := by
    fin_cases i <;> simp only [mix,Matrix.cons_val,Matrix.cons_val_zero,Matrix.cons_val_one,Fin.reduceFinMk] <;>
      first | exact (h _ _).add_left (h _ _) | exact (h _ _).sub_left (h _ _)
  have mm : Commute (mix A i) (mix A j) := by
    fin_cases j <;> simp only [mix,Matrix.cons_val,Matrix.cons_val_zero,Matrix.cons_val_one,Fin.reduceFinMk] <;>
      first | exact (m _ _).add_right (m _ _) | exact (m _ _).sub_right (m _ _)
  simp only [half,Matrix.smul_mul,Matrix.mul_smul,mm.eq]

theorem blocks_commute (A : Quad ι) (i j : Fin 4) : blocks A i*blocks A j=blocks A j*blocks A i := by
  simp only [blocks,← Matrix.mul_kronecker_mul,outer_comm i j,half_comm A i j]

theorem blocks_partition (A : Quad ι) : SignedPartition (blocks A) := by
  rintro ⟨i,r⟩ ⟨j,s⟩
  have pick (a b c d : ℚ) (ha : a=1 ∨ a= -1) (hb : b=1 ∨ b= -1)
      (hc : c=1 ∨ c= -1) (hd : d=1 ∨ d= -1) :
      ∃ k : Fin 4, ((outer k i j*(1/2)*![a+b,a-b,c+d,c-d] k)=1 ∨
        (outer k i j*(1/2)*![a+b,a-b,c+d,c-d] k)= -1) ∧
        ∀ l : Fin 4, l≠k → outer l i j*(1/2)*![a+b,a-b,c+d,c-d] l=0 := by
    rcases ha with rfl|rfl <;> rcases hb with rfl|rfl <;> rcases hc with rfl|rfl <;>
      rcases hd with rfl|rfl <;> fin_cases i <;> fin_cases j <;> decide +kernel
  have entries (k : Fin 4) : blocks A k (i,r) (j,s)=
      outer k i j*(1/2)*![A.val 0 r s+A.val 1 r s,A.val 0 r s-A.val 1 r s,
        A.val 2 r s+A.val 3 r s,A.val 2 r s-A.val 3 r s] k := by
    fin_cases k <;> simp [blocks,half,mix,mul_assoc,mul_add,mul_sub]
  simp only [entries]
  exact pick _ _ _ _ (A.signs 0 r s) (A.signs 1 r s) (A.signs 2 r s) (A.signs 3 r s)
private theorem half_norm (A : Quad ι) :
    (∑i,half A i*(half A i).transpose)=(2*(Fintype.card ι:ℚ)) • 1 := by
  have norm := A.norm
  simp [A.symmetric,Fin.sum_univ_succ] at norm
  simp only [half_sym]
  simp [half,mix,Fin.sum_univ_succ,smul_smul,
    add_mul,mul_add,sub_mul,mul_sub,smul_add,smul_sub]
  ext r s
  have he := congrArg (fun M : Matrix ι ι ℚ => M r s) norm
  simp only [Matrix.add_apply,Matrix.sub_apply,Matrix.smul_apply,smul_eq_mul] at he ⊢
  linear_combination (1/2:ℚ)*he

theorem blocks_norm (A : Quad ι) :
    (∑i,blocks A i*(blocks A i).transpose)=(2*(Fintype.card ι:ℚ)) • 1 := by
  have d (i : Fin 4) : blocks A i*(blocks A i).transpose=
      (1 : Matrix (Fin 2) (Fin 2) ℚ) ⊗ₖ (half A i*(half A i).transpose) := by
    rw [blocks,transpose_tensor,← Matrix.mul_kronecker_mul,orth]
  simp only [d]
  have sum : (∑i,(1 : Matrix (Fin 2) (Fin 2) ℚ) ⊗ₖ (half A i*(half A i).transpose))=
      (1 : Matrix (Fin 2) (Fin 2) ℚ) ⊗ₖ (∑i,half A i*(half A i).transpose) := by
    ext ⟨i,r⟩ ⟨j,s⟩; simp [Matrix.sum_apply,Finset.mul_sum]
  rw [sum,half_norm,Matrix.kronecker_smul,Matrix.one_kronecker_one]

end ButsonTowers.WilliamsonProduct
