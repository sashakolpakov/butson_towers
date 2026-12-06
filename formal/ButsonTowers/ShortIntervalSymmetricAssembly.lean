import ButsonTowers.ShortIntervalCliffordData
import ButsonTowers.OrthogonalSubstitution

namespace ButsonTowers.ShortIntervalSymmetric
open scoped Kronecker
open ShortIntervalClifford

def SymmetricHadamardExists (n : ℕ) : Prop :=
  ∃ H : Matrix (Fin n) (Fin n) ℚ, IsHadamard H ∧ H.transpose=H

/-- The two signs of time reversal give commuting sets separately and
anticommuting cross terms after reflection. Their supports partition the square. -/
structure Reflected (k : ℕ) (β : Type) [Fintype β] [DecidableEq β] where
  A : Fin k → Matrix β β ℚ
  B : Fin k → Matrix β β ℚ
  aSym : ∀ i, (A i).transpose=A i
  bSym : ∀ i, (B i).transpose=B i
  aComm : ∀ i j, A i*A j=A j*A i
  bComm : ∀ i j, B i*B j=B j*B i
  cross : ∀ i j, A i*B j= -(B j*A i)
  supports : SignedPartition (Sum.elim A B)
  norm : (∑ i, A i*A i) + (∑ i, B i*B i)=(Fintype.card β:ℚ) • 1

theorem symmetric_of_card {ι : Type} [Fintype ι] [DecidableEq ι]
    (H : Matrix ι ι ℚ) (hH : IsHadamard H) (sym : H.transpose=H) {n : ℕ}
    (card : Fintype.card ι=n) : SymmetricHadamardExists n := by
  let e := (Fintype.equivFinOfCardEq card).symm
  refine ⟨H.submatrix e e,hadamard_reindex H e hH,?_⟩
  change H.transpose.submatrix e e=_
  rw [sym]

theorem assemble {k d : ℕ} {β : Type} [Fintype β] [DecidableEq β] [Nonempty β] [NeZero d]
    (T : Reflected k β) (F : Families k d) :
    SymmetricHadamardExists (Fintype.card β*d) := by
  let A := Sum.elim T.A T.B
  let P := Sum.elim F.P F.Q
  let H := tensorSubstitute A P
  have asy (i) : (A i).transpose=A i := by cases i with | inl i => exact T.aSym i | inr i => exact T.bSym i
  have psy (i) : (P i).transpose=P i := by cases i with | inl i => exact F.pSym i | inr i => exact F.qSym i
  have psq (i) : P i*P i=(d:ℚ) • 1 := by cases i with | inl i => exact F.pSq i | inr i => exact F.qSq i
  have sym : H.transpose=H := by simp only [H,tensorSubstitute,Matrix.transpose_sum,transpose_tensor,asy,psy]
  have sign : IsSignMatrix H := tensor_substitute_flat A P T.supports (by
    rintro (i|i)
    · exact F.pSign i
    · exact F.qSign i)
  let prod := fun i j => (A i*A j) ⊗ₖ (P i*P j)
  have cancel (i j) (h : i≠j) : prod i j + prod j i=0 := by
    cases i with
    | inl i =>
      cases j with
      | inl j =>
        change (T.A i*T.A j) ⊗ₖ (F.P i*F.P j) + (T.A j*T.A i) ⊗ₖ (F.P j*F.P i) = 0
        rw [T.aComm i j,F.pAnti i j (fun e => h (congrArg Sum.inl e))]
        ext ⟨x,u⟩ ⟨y,v⟩
        simp
      | inr j =>
        change (T.A i*T.B j) ⊗ₖ (F.P i*F.Q j) + (T.B j*T.A i) ⊗ₖ (F.Q j*F.P i) = 0
        rw [T.cross i j,F.cross i j]
        ext ⟨x,u⟩ ⟨y,v⟩
        simp
    | inr i =>
      cases j with
      | inl j =>
        change (T.B i*T.A j) ⊗ₖ (F.Q i*F.P j) + (T.A j*T.B i) ⊗ₖ (F.P j*F.Q i) = 0
        rw [T.cross j i,F.cross j i]
        ext ⟨x,u⟩ ⟨y,v⟩
        simp
      | inr j =>
        change (T.B i*T.B j) ⊗ₖ (F.Q i*F.Q j) + (T.B j*T.B i) ⊗ₖ (F.Q j*F.Q i) = 0
        rw [T.bComm i j,F.qAnti i j (fun e => h (congrArg Sum.inr e))]
        ext ⟨x,u⟩ ⟨y,v⟩
        simp
  have weight : (∑ i, A i*A i)=(Fintype.card β:ℚ) • 1 := by
    simpa only [Fintype.sum_sum_type,Sum.elim_inl,Sum.elim_inr,A] using T.norm
  have gram : H*H=((Fintype.card β:ℚ)*d) • 1 := by
    calc
      H*H = ∑ i, ∑ j, prod i j := by
        simp only [H,tensorSubstitute,Matrix.sum_mul,Matrix.mul_sum,prod,←Matrix.mul_kronecker_mul]
        exact Finset.sum_comm
      _ = ∑ i, prod i i := skew_double_sum prod cancel
      _ = (∑ i, A i*A i) ⊗ₖ ((d:ℚ) • (1 : Matrix (Fin d) (Fin d) ℚ)) := by
        simp only [prod,psq]
        ext ⟨x,u⟩ ⟨y,v⟩
        simp only [Matrix.sum_apply,Matrix.kroneckerMap_apply,Finset.sum_mul]
      _ = _ := by rw [weight,Matrix.smul_kronecker,Matrix.kronecker_smul,Matrix.one_kronecker_one,smul_smul]
  apply symmetric_of_card H _ sym (by simp)
  exact ⟨Fintype.card_pos,sign,by simpa [sym] using gram⟩

end ButsonTowers.ShortIntervalSymmetric
