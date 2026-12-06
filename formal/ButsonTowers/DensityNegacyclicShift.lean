import ButsonTowers.Existence
import Mathlib.Data.Matrix.Composition
import Mathlib.LinearAlgebra.Matrix.Reindex
import Mathlib.Algebra.Polynomial.AlgebraMap
import Mathlib.Logic.Equiv.Fin.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.SplitIfs

namespace ButsonTowers.DensityNegacyclic
open Polynomial

/-- The signed cyclic shift has +1 on the upper diagonal and -1 at the wrap. -/
def shift (n : ℕ) : Matrix (Fin n) (Fin n) ℚ := fun i j =>
  if j.val=i.val+1 then 1 else if i.val+1=n ∧ j.val=0 then -1 else 0

private def next {s : ℕ} (x : Fin s) : Fin s :=
  if h : x.val+1<s then ⟨x.val+1,h⟩ else ⟨0,by have := x.isLt; omega⟩

private theorem next_injective (s : ℕ) : Function.Injective (@next s) := by
  intro i j eq
  apply Fin.ext
  have vals := congrArg Fin.val eq
  dsimp [next] at vals
  split at vals <;> split at vals <;> simp_all
  omega

private theorem shift_row {s : ℕ} (i j : Fin s) :
    shift s i j=if j=next i then (if i.val+1=s then -1 else 1) else 0 := by
  have hI := i.isLt
  have hJ := j.isLt
  dsimp [shift,next]
  split <;> split <;> split <;> simp_all [Fin.ext_iff] <;> omega

theorem shift_orthogonal (s : ℕ) : shift s*(shift s).transpose=1 := by
  ext i j
  simp only [Matrix.mul_apply,Matrix.transpose_apply,shift_row]
  by_cases eq : i=j
  · subst j
    by_cases wrap : i.val+1=s <;> simp [wrap]
  · have ne : next i ≠ next j := fun h => eq (next_injective s h)
    by_cases wrap : j.val+1=s <;> simp [eq,ne.symm,wrap]

theorem shift_normal (s : ℕ) : Commute (shift s) (shift s).transpose := by
  exact (shift_orthogonal s).trans (mul_eq_one_comm.mp (shift_orthogonal s)).symm

def reverse (s : ℕ) : Matrix (Fin s) (Fin s) ℚ :=
  fun i j => if j=Fin.rev i then 1 else 0

theorem shift_reverse (s : ℕ) : reverse s*(shift s).transpose=shift s*reverse s := by
  ext i j
  have inv (k : Fin s) : j=Fin.rev k ↔ k=Fin.rev j := by
    constructor <;> intro he <;> simp_all
  have hi := i.isLt
  have hj := j.isLt
  have nonwrap : s-(i.val+1)=j.val+1 ↔ s-(j.val+1)=i.val+1 := by omega
  have wrap : (j.val+1=s ∧ s-(i.val+1)=0) ↔ (i.val+1=s ∧ s-(j.val+1)=0) := by omega
  simp only [Matrix.mul_apply,reverse,Matrix.transpose_apply,inv,ite_mul,mul_ite,
    one_mul,mul_one,zero_mul,mul_zero,Finset.sum_ite_eq',Finset.mem_univ,ite_true]
  simp only [shift,Fin.val_rev,nonwrap,wrap]
  split_ifs <;> rfl

def parity (s : ℕ) : Fin 2 × Fin s ≃ Fin (2*s) :=
  ((Equiv.prodComm _ _).trans finProdFinEquiv).trans (finCongr (Nat.mul_comm s 2))

theorem parity_val {s : ℕ} (p : Fin 2) (i : Fin s) :
    ((parity s (p,i)):ℕ)=p.val+2*i.val := rfl

/-- Matrix with polynomial entries that encodes the parity split of one signed shift. -/
noncomputable def symbolic : Matrix (Fin 2) (Fin 2) ℚ[X] :=
  fun i j => if i=0 ∧ j=1 then 1 else if i=1 ∧ j=0 then X else 0

private noncomputable def blockMap (s : ℕ) :
    Matrix (Fin 2) (Fin 2) ℚ[X] →ₐ[ℚ] Matrix (Fin 2 × Fin s) (Fin 2 × Fin s) ℚ :=
  (Matrix.compAlgEquiv (Fin 2) (Fin s) ℚ ℚ).toAlgHom.comp (aeval (shift s)).mapMatrix

theorem blockMap_entry {s : ℕ} (A : Matrix (Fin 2) (Fin 2) ℚ[X])
    (p d : Fin 2) (i j : Fin s) :
    blockMap s A (p,i) (d,j) = aeval (shift s) (A p d) i j := rfl

theorem parity_shift (s : ℕ) :
    (shift (2*s)).submatrix (parity s) (parity s) = blockMap s symbolic := by
  ext ⟨p,i⟩ ⟨d,j⟩
  rw [blockMap_entry]
  have hi := i.isLt
  have hj := j.isLt
  fin_cases p <;> fin_cases d <;>
    simp only [Matrix.submatrix_apply,shift,parity_val,symbolic] <;>
    norm_num [Matrix.one_apply,Fin.ext_iff,shift]
  all_goals first | omega | (split_ifs <;> first | rfl | (exfalso; omega))

/-- Every block of a polynomial in the length-2s shift becomes a polynomial in
the length-s shift. The witness polynomial is a literal entry of p(symbolic). -/
theorem parity_polynomial (s : ℕ) (p : ℚ[X]) (i j : Fin 2) :
    ∃ f : ℚ[X], (fun a b => aeval (shift (2*s)) p (parity s (i,a)) (parity s (j,b))) =
      aeval (shift s) f := by
  refine ⟨aeval symbolic p i j,?_⟩
  let r := (Matrix.reindexAlgEquiv ℚ ℚ (parity s).symm).toAlgHom
  have eq : r (shift (2*s)) = blockMap s symbolic := parity_shift s
  have poly := aeval_algHom_apply r (shift (2*s)) p
  rw [eq,aeval_algHom_apply] at poly
  ext a b
  exact (congrArg (fun M : Matrix (Fin 2×Fin s) (Fin 2×Fin s) ℚ => M (i,a) (j,b)) poly).symm

end ButsonTowers.DensityNegacyclic
