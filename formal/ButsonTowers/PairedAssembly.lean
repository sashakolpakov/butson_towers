import ButsonTowers.PairedBlocks
import ButsonTowers.PairedTransfer
import ButsonTowers.PairedBorder
import ButsonTowers.PaleyPairedCore
import ButsonTowers.Existence

namespace ButsonTowers.PairedTransfer

open scoped Kronecker BigOperators
open PairedBorder

abbrev Base (T : Type*) := (Fin 2 × T) × Fin 2

def coreEquiv {T : Type*} : Core T ≃ (Base T ⊕ Base T) where
  toFun := fun ⟨⟨⟨s,h⟩,c⟩,t⟩ => if c=0 then .inl ((s,t),h) else .inr ((s,t),h)
  invFun
    | .inl ((s,t),h) => (((s,h),0),t)
    | .inr ((s,t),h) => (((s,h),1),t)
  left_inv := by rintro ⟨⟨⟨s,h⟩,c⟩,t⟩; fin_cases c <;> rfl
  right_inv := by rintro (⟨⟨s,t⟩,h⟩|⟨⟨s,t⟩,h⟩) <;> rfl

variable {T : Type*} [Fintype T] [DecidableEq T]

def rawU (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ) :
    Matrix (Base T ⊕ Base T) (Base T ⊕ Base T) ℚ :=
  Matrix.fromBlocks (Q ⊗ₖ hTwo) 0 0 (Q ⊗ₖ hTwo)

def U (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ) : Matrix (Core T) (Core T) ℚ :=
  (rawU Q).submatrix coreEquiv coreEquiv

def V (F : Matrix (Base T) (Base T) ℚ) : Matrix (Core T) (Core T) ℚ :=
  (linked tileDiagonal F).submatrix coreEquiv coreEquiv

private theorem pulled_gram {α β : Type*} [Fintype α] [Fintype β]
    (e : β ≃ α) (M : Matrix α α ℚ) :
    M.submatrix e e * (M.submatrix e e).transpose = (M*M.transpose).submatrix e e := by
  change M.submatrix e e * M.transpose.submatrix e e = _
  exact Matrix.submatrix_mul_equiv _ _ _ _ _

private theorem rawU_gram (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ) :
    rawU Q * (rawU Q).transpose =
    Matrix.fromBlocks ((Q*Q.transpose) ⊗ₖ ((2:ℚ) • (1 : Matrix (Fin 2) (Fin 2) ℚ))) 0 0
      ((Q*Q.transpose) ⊗ₖ ((2:ℚ) • (1 : Matrix (Fin 2) (Fin 2) ℚ))) := by
  have h : (Q ⊗ₖ hTwo).transpose = Q.transpose ⊗ₖ hTwo := by
    change Q.transpose ⊗ₖ hTwo.transpose = _
    rw [hTwo_symm]
  simp only [rawU, Matrix.fromBlocks_transpose, Matrix.fromBlocks_multiply, h,
    Matrix.transpose_zero, mul_zero, zero_mul, add_zero, zero_add, ← Matrix.mul_kronecker_mul,
    hTwo_square]

private theorem U_gram (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ) (q : ℚ)
    (hg : ∀ i j, (Q*Q.transpose) i j =
      (if i=j then q else 0)-(if i.1=j.1 then 2 else 0)) (i j : Core T) :
    (U Q*(U Q).transpose) i j =
      (if i=j then 2*q else 0) - (if i.1=j.1 then 4 else 0) := by
  rcases i with ⟨⟨⟨s,h⟩,c⟩,t⟩
  rcases j with ⟨⟨⟨s',h'⟩,c'⟩,t'⟩
  simp only [U, pulled_gram, rawU_gram, Matrix.submatrix_apply]
  by_cases he : s=s' <;> by_cases hb : h=h' <;> by_cases ht : t=t' <;>
    fin_cases c <;> fin_cases c' <;>
    simp [coreEquiv, Matrix.smul_apply, hg, he, hb, ht] <;> ring

omit [DecidableEq T] in
private theorem U_sum (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ)
    (hs : ∀ i b, ∑ t : T, Q i (b,t) = sigmaTwo i.1 b)
    (j : Core T) (l : Lane) : (∑ t : T, U Q j (l,t))=sigma j.1 l := by
  rcases j with ⟨⟨⟨s,h⟩,c⟩,t⟩
  rcases l with ⟨⟨s',h'⟩,c'⟩
  fin_cases c <;> fin_cases c' <;>
    simp [U,rawU,coreEquiv,Matrix.submatrix_apply,
      ← Finset.sum_mul,hs,sigma] <;>
    fin_cases h <;> fin_cases h' <;> simp [hTwo]

private theorem V_gram [Nonempty T] (F : Matrix (Base T) (Base T) ℚ)
    (hF : IsHadamard F) (q : ℚ) (hq : q=2*(Fintype.card T : ℚ)+1)
    (i j : Core T) : (V F*(V F).transpose) i j = if i=j then 2*q else 0 := by
  let b : ℚ := Fintype.card (Base T)
  have hb : b ≠ 0 := by dsimp [b]; exact_mod_cast hF.1.ne'
  have hscale : b+2=2*q := by simp [b,Base,Fintype.card_prod,hq];ring
  simp only [V, pulled_gram, linked_gram tileDiagonal F b tileDiagonal_symm tileDiagonal_square
    hF.2.2 (transpose_gram F b hb hF.2.2),Matrix.submatrix_apply]
  by_cases h : i=j <;> simp [h, Matrix.smul_apply,hscale]

private theorem raw_flat (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ)
    (hd : ∀ i, Q i i=0) (ho : ∀ i j, i≠j → Q i j=1 ∨ Q i j= -1)
    (F : Matrix (Base T) (Base T) ℚ) (hF : PairedDesign.Paired F)
    (i j : Base T ⊕ Base T) :
    (rawU Q i j=0 ∧ (linked tileDiagonal F i j=1 ∨ linked tileDiagonal F i j= -1)) ∨
    (linked tileDiagonal F i j=0 ∧ (rawU Q i j=1 ∨ rawU Q i j= -1)) := by
  have hh : IsSignMatrix hTwo := by unfold IsSignMatrix; decide +kernel
  have self (a b : Fin 2 × T) (x y : Fin 2) :
      (((Q ⊗ₖ hTwo) (a,x) (b,y)=0) ∧
        (tileDiagonal (a,x) (b,y)=1 ∨ tileDiagonal (a,x) (b,y)= -1)) ∨
      (tileDiagonal (a,x) (b,y)=0 ∧
        ((Q ⊗ₖ hTwo) (a,x) (b,y)=1 ∨ (Q ⊗ₖ hTwo) (a,x) (b,y)= -1)) := by
    by_cases h : a=b
    · subst b
      simpa [tileDiagonal,hd,Matrix.kronecker_apply] using hh x y
    · right
      rcases ho _ _ h with ha|ha <;> rcases hh x y with hs|hs <;>
        simp [tileDiagonal,h,ha,hs]
  rcases i with ⟨a,x⟩|⟨a,x⟩ <;> rcases j with ⟨b,y⟩|⟨b,y⟩
  · exact self a b x y
  · exact Or.inl ⟨rfl,hF.1.2.1 _ _⟩
  · exact Or.inl ⟨rfl,opposite_tile_sign F hF.1.2.1 hF.2 _ _⟩
  · exact self a b x y

/-- Kline's skew-conference transfer in punctured-core form. The four hypotheses
on Q describe its diagonal, off-diagonal signs, Gram and the two half sums. -/
theorem skew_transfer [Nonempty T] (Q : Matrix (Fin 2 × T) (Fin 2 × T) ℚ)
    (hd : ∀ i, Q i i=0) (ho : ∀ i j, i≠j → Q i j=1 ∨ Q i j= -1)
    (q : ℚ) (hq : q=2*(Fintype.card T : ℚ)+1)
    (hg : ∀ i j, (Q*Q.transpose) i j =
      (if i=j then q else 0)-(if i.1=j.1 then 2 else 0))
    (hs : ∀ i b, ∑ t : T, Q i (b,t)=sigmaTwo i.1 b)
    (F : Matrix (Base T) (Base T) ℚ) (hF : PairedDesign.Paired F) :
    IsHadamard (joined (U Q) (V F)) :=
  joined_hadamard _ _ q hq (U_gram Q q hg) (V_gram F hF.1 q hq)
    (U_sum Q hs) (fun i j => raw_flat Q hd ho F hF (coreEquiv i) (coreEquiv j))

/-- A paired input of order twice (q−1) gives a real Hadamard of order 8q
for every finite field of cardinality q = 3 mod 4. -/
theorem field_transfer (F : Type) [Field F] [Fintype F] [DecidableEq F]
    {K : Type*} [Fintype K] [DecidableEq K]
    (P : Matrix (K × Fin 2) (K × Fin 2) ℚ) (hP : PairedDesign.Paired P)
    (hmod : Fintype.card F % 4 = 3) (hK : Fintype.card K+1=Fintype.card F) :
    HadamardExists (8 * Fintype.card F) := by
  classical
  let n := Fintype.card F / 2
  have hn : Fintype.card F = 2*n+1 := by dsimp [n]; omega
  letI : NeZero n := ⟨by dsimp [n]; omega⟩
  obtain ⟨Q,hdiag,hoff,hgram,hsum⟩ := PaleyPairedCore.field_core (F:=F) hn hmod
  let e : (Fin 2 × Fin n) ≃ K := Fintype.equivOfCardEq (by
    simp [Fintype.card_prod];omega)
  let E := e.prodCongr (Equiv.refl (Fin 2))
  let P' := P.submatrix E E
  have hp : PairedDesign.Paired P' := ⟨hadamard_reindex P E hP.1, fun i j => hP.2 (e i) (e j)⟩
  have hq : (Fintype.card F : ℚ) = 2 * (Fintype.card (Fin n) : ℚ)+1 := by
    simpa using (show (Fintype.card F : ℚ)=2*(n:ℚ)+1 by exact_mod_cast hn)
  apply hadamard_exists_of_card _
    (skew_transfer Q hdiag hoff (Fintype.card F) hq hgram hsum P' hp)
  simp [Index, Core, Lane, Fintype.card_sum, Fintype.card_prod]
  omega

end ButsonTowers.PairedTransfer
