import ButsonTowers.ShortIntervalMatrixClasses
import ButsonTowers.UnrealRankCopies
import Mathlib.LinearAlgebra.Matrix.Reindex

namespace ButsonTowers.BlockBootstrap
open Matrix
abbrev ModThree := ZMod 3
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def pair {R : Type*} [Neg R] (A B : Matrix ι ι R) : Matrix (ι⊕ι) (ι⊕ι) R :=
  fromBlocks A B A (-B)

theorem pair_hadamard (A B : Matrix ι ι ℚ) (hA : IsHadamard A) (hB : IsHadamard B) :
    IsHadamard (pair A B) := by
  refine ⟨by simpa [Fintype.card_sum] using Nat.add_pos_left hA.1 (Fintype.card ι), ?_, ?_⟩
  · intro i j
    cases i with
    | inl i => cases j with
               | inl j => exact hA.2.1 i j
               | inr j => exact hB.2.1 i j
    | inr i => cases j with
               | inl j => exact hA.2.1 i j
               | inr j => rcases hB.2.1 i j with h | h <;> simp [pair,h]
  · rw [pair, fromBlocks_transpose, fromBlocks_multiply, Matrix.transpose_neg,
      mul_neg, neg_mul, neg_mul_neg, hA.2.2, hB.2.2]
    ext i j
    cases i <;> cases j <;> simp [Fintype.card_sum, add_smul, Matrix.one_apply] <;> split <;> simp_all

private theorem rank_diag (A B : Matrix ι ι ModThree) :
    (fromBlocks A 0 0 B).rank = A.rank+B.rank := by
  classical
  let D := fromBlocks A 0 0 B
  let R := LinearMap.range D.mulVecLin
  let Ra := LinearMap.range A.mulVecLin
  let Rb := LinearMap.range B.mulVecLin
  have eq (x : ι⊕ι → ModThree) : D.mulVecLin x =
      Sum.elim (A.mulVecLin (x ∘ Sum.inl)) (B.mulVecLin (x ∘ Sum.inr)) := by
    simp [D, Matrix.mulVecLin_apply, Matrix.fromBlocks_mulVec]
  let L : R →ₗ[ModThree] Ra × Rb := {
    toFun := fun z =>
      (⟨z.val ∘ Sum.inl, by
        obtain ⟨w,hw⟩ := z.property
        refine ⟨w ∘ Sum.inl, ?_⟩
        funext i
        exact (congrFun ((eq w).symm.trans hw) (Sum.inl i))⟩,
       ⟨z.val ∘ Sum.inr, by
        obtain ⟨w,hw⟩ := z.property
        refine ⟨w ∘ Sum.inr, ?_⟩
        funext i
        exact (congrFun ((eq w).symm.trans hw) (Sum.inr i))⟩)
    map_add' := by intros; rfl
    map_smul' := by intros; rfl }
  have bij : Function.Bijective L := by
    constructor
    · intro x y h
      apply Subtype.ext
      funext i
      cases i with
      | inl i => exact congrArg (fun z : Ra × Rb => z.1.val i) h
      | inr i => exact congrArg (fun z : Ra × Rb => z.2.val i) h
    · rintro ⟨a,b⟩
      obtain ⟨x,hx⟩ := a.property
      obtain ⟨y,hy⟩ := b.property
      let v := Sum.elim x y
      refine ⟨⟨D.mulVecLin v,⟨v,rfl⟩⟩,?_⟩
      apply Prod.ext
      · apply Subtype.ext
        funext i
        change D.mulVecLin v (Sum.inl i) = a.val i
        rw [eq]; exact congrFun hx i
      · apply Subtype.ext
        funext i
        change D.mulVecLin v (Sum.inr i) = b.val i
        rw [eq]; exact congrFun hy i
  have dim := (LinearEquiv.ofBijective L bij).finrank_eq
  simpa [R,Ra,Rb,D,Matrix.rank,Module.finrank_prod] using dim

/-- A two-block Sylvester step adds the ternary ranks, regardless of the
relative positions of the two input row spaces. -/
theorem pair_rank (A B : Matrix ι ι ModThree) : (pair A B).rank = A.rank+B.rank := by
  let I : Matrix ι ι ModThree := 1
  let W := pair I I
  let D := fromBlocks A 0 0 B
  have hw : W * D = pair A B := by simp [W,D,I,pair,fromBlocks_multiply]
  have scalar (x : ModThree) : (2:ModThree)*(x+x)=x := by
    calc (2:ModThree)*(x+x) = (4:ModThree)*x := by ring
         _ = x := by rw [show (4:ModThree)=1 by decide]; exact one_mul _
  have back : ((2:ModThree) • W)*pair A B=D := by
    rw [Matrix.smul_mul]
    simp only [W,I,D,pair,fromBlocks_multiply,Matrix.one_mul,neg_mul,Matrix.mul_neg,neg_neg,
      add_neg_cancel, neg_add_cancel]
    ext i j
    cases i <;> cases j <;> simp [Matrix.smul_apply, smul_eq_mul, scalar]
  apply le_antisymm
  · calc
      (pair A B).rank = (W*D).rank := congrArg Matrix.rank hw.symm
      _ ≤ D.rank := Matrix.rank_mul_le_right _ _
      _ = _ := rank_diag A B
  · calc
      A.rank+B.rank = D.rank := (rank_diag A B).symm
      _ = (((2:ModThree) • W)*pair A B).rank := congrArg Matrix.rank back.symm
      _ ≤ _ := Matrix.rank_mul_le_right _ _

end ButsonTowers.BlockBootstrap
