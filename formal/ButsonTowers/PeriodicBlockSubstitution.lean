import ButsonTowers.Construction
import ButsonTowers.PeriodicBlockData
import ButsonTowers.GSAlgebra
import Mathlib.Tactic

/-! The periodic T-matrix substitution for 4-by-4 blocks in a commutative
transpose-closed algebra with a reversing permutation. -/
namespace ButsonTowers.PeriodicBlockSubstitution
open scoped Kronecker
open GroupAlgebra

variable {ι κ : Type} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]

private theorem reverse_entry (r : κ→κ) (hr : Function.Involutive r) (M : Matrix κ κ ℚ) (i j : κ) :
    (M*reversal r) i j=M i (r j) := by
  have h (x : κ) : j=r x ↔ x=r j := by
    constructor
    · intro he; exact (hr x).symm.trans (congrArg r he).symm
    · intro he; exact (hr j).symm.trans (congrArg r he).symm
  simp [Matrix.mul_apply, reversal, h]

private theorem reverse_self (r : κ→κ) (hr : Function.Involutive r) :
    (reversal r).transpose=reversal r ∧ reversal r*reversal r=1 := by
  have he (i j : κ) : i=r j ↔ j=r i := by
    constructor
    · intro h; exact (hr j).symm.trans (congrArg r h).symm
    · intro h; exact (hr i).symm.trans (congrArg r h).symm
  constructor
  · ext i j; simp [Matrix.transpose_apply, reversal, he i j]
  · ext i j; rw [reverse_entry r hr]
    simp [reversal, Matrix.one_apply,hr.injective.eq_iff, eq_comm]

private theorem sum_tensor_left (M : Fin 4 → Matrix ι ι ℚ) (N : Matrix κ κ ℚ) :
    (∑ k, M k) ⊗ₖ N = ∑ k, M k ⊗ₖ N := by
  ext ⟨i,a⟩ ⟨j,b⟩
  simp [Matrix.sum_apply, Matrix.kronecker_apply, Finset.sum_mul]

private theorem sum_tensor_right (M : Matrix ι ι ℚ) (N : Fin 4 → Matrix κ κ ℚ) :
    M ⊗ₖ (∑ k, N k) = ∑ k, M ⊗ₖ N k := by
  ext ⟨i,a⟩ ⟨j,b⟩
  simp [Matrix.sum_apply, Matrix.kronecker_apply, Finset.mul_sum]

theorem combined_norm (T : Fin 4 → Matrix ι ι ℚ) (data : Blocks κ) (w : ℚ)
    (norm : (∑ k, T k*(T k).transpose)=w • 1) :
    (∑ j, (∑ k, T k ⊗ₖ data.N k j)*(∑ k, T k ⊗ₖ data.N k j).transpose) =
      ((4*(Fintype.card κ:ℚ))*w) • 1 := by
  have expand (j : Fin 4) :
      (∑ k, T k ⊗ₖ data.N k j)*(∑ k, T k ⊗ₖ data.N k j).transpose =
      ∑ k, ∑ l, (T k*(T l).transpose) ⊗ₖ (data.N k j*(data.N l j).transpose) := by
    rw [Matrix.transpose_sum,Matrix.sum_mul]
    apply Finset.sum_congr rfl
    intro k _
    rw [Matrix.mul_sum]
    simp only [transpose_tensor, ← Matrix.mul_kronecker_mul]
  simp_rw [expand]
  rw [Finset.sum_comm]
  calc
    _ = ∑ k, ∑ l, (T k*(T l).transpose) ⊗ₖ (∑ j, data.N k j*(data.N l j).transpose) := by
      apply Finset.sum_congr rfl
      intro k _
      rw [Finset.sum_comm]
      simp_rw [sum_tensor_right]
    _ = ∑ k, (4*(Fintype.card κ:ℚ)) • ((T k*(T k).transpose) ⊗ₖ (1:Matrix κ κ ℚ)) := by
      apply Finset.sum_congr rfl
      intro k _
      rw [Finset.sum_eq_single k]
      · rw [data.gram,if_pos rfl,Matrix.kronecker_smul]
      · intro l _ hl
        rw [data.gram,if_neg (Ne.symm hl), Matrix.kronecker_zero]
      · simp
    _ = _ := by
      rw [← Finset.smul_sum, ← sum_tensor_left, norm, Matrix.smul_kronecker,
        Matrix.one_kronecker_one, smul_smul]

private theorem gs_exists (A : Fin 4 → Matrix ι ι ℚ) (r : ι → ι) (hr : Function.Involutive r)
    (positive : 0<Fintype.card ι) (sign : ∀ j, IsSignMatrix (A j))
    (norm : (∑ j, A j*(A j).transpose)=(4*(Fintype.card ι:ℚ)) • 1)
    (rev : ∀ i, reversal r*(A i).transpose=A i*reversal r)
    (comm : ∀ i j, A i*A j=A j*A i)
    (tcomm : ∀ i j, (A i).transpose*A j=A j*(A i).transpose) :
    HadamardExists (4*Fintype.card ι) := by
  let J := reversal r
  let B := GSAlgebra.blocks A J
  let H := GoethalsSeidel.flatten B
  have st (M : Matrix ι ι ℚ) : star M=M.transpose := by
    rw [Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial]
  have gr := GSAlgebra.blocks_gram A J (by rw [st]; exact (reverse_self r hr).1)
    (reverse_self r hr).2 (by simpa only [st] using rev) comm (by simpa only [st] using tcomm)
  have gram : B*B.conjTranspose=Matrix.diagonal (fun _ : Fin 4 => (4*(Fintype.card ι:ℚ)) • 1) := by
    simpa only [st,norm,B] using gr
  apply hadamard_exists_of_card H
  · refine ⟨by simpa using Nat.mul_pos (by decide : 0<4) positive, ?_, ?_⟩
    · rintro ⟨k,i⟩ ⟨l,j⟩
      have neg (x : ℚ) (hx : x=1 ∨ x= -1) : -x=1 ∨ -x= -1 := by rcases hx with e|e <;> simp [e]
      fin_cases k <;> fin_cases l <;>
        simp only [H,B,J,GoethalsSeidel.flatten,GSAlgebra.blocks, Matrix.of_apply,
          Matrix.cons_val_zero,Matrix.cons_val_one,Matrix.cons_val,Fin.reduceFinMk,
          Matrix.neg_apply,st,reverse_entry r hr, Matrix.transpose_apply] <;>
        first | apply sign | exact neg _ (sign _ _ _)
    · ext i j
      obtain ⟨k,u⟩ := i
      obtain ⟨l,v⟩ := j
      have hh := congrArg (fun W : Matrix (Fin 4) (Fin 4) (Matrix ι ι ℚ) => W k l u v) gram
      by_cases he : k=l <;> simpa [H, GoethalsSeidel.flatten, Matrix.mul_apply,
        Matrix.transpose_apply, Fintype.sum_prod_type, Matrix.sum_apply, Matrix.conjTranspose_apply,
        st, Matrix.diagonal_apply, Matrix.one_apply, Matrix.smul_apply, he, Prod.ext_iff] using hh
  · simp

/-- Periodic T-matrices and the four signed blocks produce an actual square
Hadamard matrix of order 4st. -/
theorem from_t {t : ℕ} [NeZero t] [Nonempty κ] (b : Fin 4 → ZMod t → ℚ)
    (hcorr : ∀ s, (∑ i, ∑ x, b i x*b i (x+s))=if s=0 then (t:ℚ) else 0)
    (hone : ∀ x, ∃ k, (b k x=1 ∨ b k x= -1) ∧ ∀ l, l≠k → b l x=0)
    (data : Blocks κ) : HadamardExists (4*t*Fintype.card κ) := by
  let T (k : Fin 4) := regular (b k)
  let A (j : Fin 4) := ∑ k, T k ⊗ₖ data.N k j
  let r (x : ZMod t × κ) := (-x.1,data.r x.2)
  have hr : Function.Involutive r := fun ⟨i,u⟩ => by simp [r,data.involution u]
  have hJ : reversal r=GoethalsSeidel.reflection ⊗ₖ reversal data.r := by
    ext ⟨i,u⟩ ⟨j,v⟩
    by_cases hi : j= -i <;> by_cases hu : v=data.r u <;>
      simp [r,reversal,GoethalsSeidel.reflection,Matrix.kronecker_apply,Prod.ext_iff,hi,hu]
  have hpart : SignedPartition T := fun i j => hone (j-i)
  have signs (j : Fin 4) : IsSignMatrix (A j) :=
    tensor_substitute_flat T (fun k => data.N k j) hpart (fun k => data.signs k j)
  have hnorm := combined_norm T data (t:ℚ) (sum_regular_gram b t hcorr)
  have hcommT (k l : Fin 4) : T k*T l=T l*T k := regular_mul_comm _ _
  have htcT (k l : Fin 4) : (T k).transpose*T l=T l*(T k).transpose := by
    change (regular (b k)).transpose*regular (b l)=regular (b l)*(regular (b k)).transpose
    rw [← regular_involution, regular_mul_comm]
  have revT (k : Fin 4) : GoethalsSeidel.reflection*(T k).transpose=T k*GoethalsSeidel.reflection := by
    change GoethalsSeidel.reflection*(regular (b k)).transpose=regular (b k)*GoethalsSeidel.reflection
    rw [← regular_involution, GoethalsSeidel.reflection_regular, involution_involution]
  have rev (j : Fin 4) : reversal r*(A j).transpose=A j*reversal r := by
    simp only [hJ,A,Matrix.transpose_sum,transpose_tensor,Matrix.mul_sum,Matrix.sum_mul,
      ← Matrix.mul_kronecker_mul,revT,data.reverse]
  have comm (i j : Fin 4) : A i*A j=A j*A i := by
    simp only [A, Matrix.sum_mul,Matrix.mul_sum,← Matrix.mul_kronecker_mul]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro k _
    apply Finset.sum_congr rfl; intro l _
    rw [hcommT,data.commute]
  have tcomm (i j : Fin 4) : (A i).transpose*A j=A j*(A i).transpose := by
    simp only [A, Matrix.transpose_sum, transpose_tensor, Matrix.sum_mul, Matrix.mul_sum,
      ← Matrix.mul_kronecker_mul]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro k _
    apply Finset.sum_congr rfl; intro l _
    rw [htcT,data.transposeCommute]
  have h := gs_exists A r hr Fintype.card_pos signs (by simpa [A, mul_assoc, mul_left_comm, mul_comm] using hnorm) rev comm tcomm
  simpa [Nat.mul_assoc] using h

end ButsonTowers.PeriodicBlockSubstitution
