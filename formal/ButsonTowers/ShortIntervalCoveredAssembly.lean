import ButsonTowers.ShortIntervalOddCover
import ButsonTowers.ShortIntervalSymmetricAssembly

namespace ButsonTowers.ShortIntervalSymmetric
noncomputable section
open scoped Kronecker
open ShortIntervalClifford

/-- The portion of the two-odd-clique theorem used here. Each label has
letter E outside the biclique and F or G on its shores. -/
def OddCliqueCovers : Prop := ∀ u v : ℕ, 0<u → 0<v →
  ∃ (p : Fin (2*u+1) → Fin (u+v+1) → Letter) (b : Fin (2*v+1) → Fin (u+v+1) → Letter),
    (∀i j,i≠j → crossingProduct (p i) (p j)= -1) ∧
    (∀i j,i≠j → crossingProduct (b i) (b j)= -1) ∧
    ∀i j,crossingProduct (p i) (b j)=1

theorem covered_substitution {γ β : Type} [Fintype γ] [DecidableEq γ]
    [Fintype β] [Nonempty β] [DecidableEq β] {h : ℕ}
    (A : γ → Matrix β β ℚ) (w : γ → Fin h → Letter) (supports : SignedPartition A)
    (asy : ∀i,(A i).transpose=A i)
    (weight : (∑i, A i*A i)=(Fintype.card β:ℚ) • 1)
    (exchange : ∀i j,i≠j → crossingProduct (w i) (w j) • (A i*A j)= -(A j*A i)) :
    SymmetricHadamardExists (Fintype.card β*16^h) := by
  let d := 16^h
  let P (i : γ) := (tensorWord (w i)).mat
  let H := tensorSubstitute A P
  have sym : H.transpose=H := by
    simp only [H,tensorSubstitute,Matrix.transpose_sum,transpose_tensor,asy,P,Flat.symm]
  have sign := tensor_substitute_flat A P supports (fun i => (tensorWord (w i)).sign)
  let prod := fun i j => (A i*A j) ⊗ₖ (P i*P j)
  have psq (i) : P i*P i=(d:ℚ) • 1 := (tensorWord (w i)).sq
  have cancel (i j) (ne:i≠j) : prod i j+prod j i=0 := by
    simp only [prod,P,tensorWord_swap (w i) (w j),Matrix.kronecker_smul]
    rw [←Matrix.smul_kronecker,exchange i j ne]
    ext
    simp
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
  exact ⟨Fintype.card_pos,sign,by simpa [sym,d] using gram⟩


/-- The two singleton supports have zero odd part. This saves two
coefficient labels when the odd cover is applied. -/
theorem finite_bound_of_reflection {β : Type} [Fintype β] [Nonempty β] [DecidableEq β]
    {s q : ℕ} (pos : 0<s) (size : Fintype.card β=2*q)
    (T : Reflected (2*s+2) β) (zero : ∀ (j : Fin (2*s+2)), ((j : ℕ) ≥ 2*s) → T.B j=0)
    (cover : OddCliqueCovers) :
    ∃ e≤min (16*s+1) (8*s+9), SymmetricHadamardExists (2^e*q) := by
  classical
  obtain ⟨pa,bo,pp,bb,pb⟩ := cover (s+1) s (by omega) pos
  let a (i : Fin (2*s+2)) := pa ⟨i.val,by omega⟩
  let b (i : Fin (2*s+2)) := bo ⟨if i.val<2*s then i.val else 0,by split <;> omega⟩
  let A := Sum.elim T.A T.B
  let words := Sum.elim a b
  have property (i j) (ne:i≠j) :
      crossingProduct (words i) (words j) • (A i*A j)= -(A j*A i) := by
    cases i with
    | inl i =>
      cases j with
      | inl j =>
        have different : (⟨i.val,by omega⟩ : Fin (2*(s+1)+1))≠⟨j.val,by omega⟩ :=
          fun e=>ne (congrArg Sum.inl (Fin.ext (congrArg (fun v : Fin (2*(s+1)+1) => v.val) e)))
        simp [words,A,a,pp _ _ different,T.aComm i j]
      | inr j =>
        simp [words,A,a,b,pb,T.cross]
    | inr i =>
      cases j with
      | inl j =>
        have swap (x y : Fin (s+1+s+1)→Letter) : crossingProduct x y=crossingProduct y x := by
          apply Finset.prod_congr rfl
          intro l _
          cases x l <;> cases y l <;> rfl
        simp [words,A,a,b,swap (b i) (a j),pb,T.cross]
      | inr j =>
        by_cases h1 : i.val<2*s
        · by_cases h2 : j.val<2*s
          · have different : (⟨i.val,by omega⟩ : Fin (2*s+1))≠⟨j.val,by omega⟩ :=
              fun e=>ne (congrArg Sum.inr (Fin.ext (congrArg (fun v : Fin (2*s+1) => v.val) e)))
            simp [words,A,b,h1,h2,bb _ _ different,T.bComm i j]
          · simp [words,A,zero j (by omega)]
        · simp [words,A,zero i (by omega)]
  have sy (i) : (A i).transpose=A i := by cases i with | inl i => exact T.aSym i | inr i => exact T.bSym i
  have norm : (∑i,A i*A i)=(Fintype.card β:ℚ) • 1 := by simpa [A,Fintype.sum_sum_type] using T.norm
  have order := covered_substitution A words T.supports sy norm property
  refine ⟨8*s+9,by omega,?_⟩
  rw [size] at order
  convert order using 1
  rw [show (16:ℕ)=2^4 by decide,←pow_mul]
  rw [show 8*s+9=4*(s+1+s+1)+1 by omega,pow_succ]
  ring

end
end ButsonTowers.ShortIntervalSymmetric
