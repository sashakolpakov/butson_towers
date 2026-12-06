import ButsonTowers.UnrealRankJordanFrame
import ButsonTowers.UnrealRankCopies

namespace ButsonTowers.UnrealRank
open scoped Kronecker
local notation "K" => ZMod 3

private def exchange (ι : Type*) (r : ℕ) : (ι ⊕ ι) × Fin r ≃ ι × (Fin r ⊕ Fin r) where
  toFun x := match x.1 with | .inl i => (i,.inl x.2) | .inr i => (i,.inr x.2)
  invFun x := match x.2 with | .inl j => (.inl x.1,j) | .inr j => (.inr x.1,j)
  left_inv := by rintro ⟨(i|i),j⟩ <;> rfl
  right_inv := by rintro ⟨i,(j|j)⟩ <;> rfl

/-- A square-zero ternary factor with maximal possible rank consists of
independent nilpotent pairs. Each pair contributes one copy of the same
two-by-two triangular block to this tensor sum. -/
theorem rank_dual_block {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
    (A B : Matrix ι ι K) (N : Matrix κ κ K) (sq : N*N=0) (half : 2*N.rank=Fintype.card κ) :
    (A ⊗ₖ (1 : Matrix κ κ K) + B ⊗ₖ N).rank =
      N.rank*(Matrix.fromBlocks A B 0 A).rank := by
  classical
  letI : Fact (Nat.Prime 3) := ⟨by decide⟩
  let r := N.rank
  obtain ⟨T,S,ts,st,intertwine⟩ := square_zero_frame N sq half
  let X := A ⊗ₖ (1 : Matrix κ κ K) + B ⊗ₖ N
  let Y := A ⊗ₖ (1 : Matrix (Fin r ⊕ Fin r) (Fin r ⊕ Fin r) K) + B ⊗ₖ jordanPairs r
  let C := (1 : Matrix ι ι K) ⊗ₖ T
  let D := (1 : Matrix ι ι K) ⊗ₖ S
  have cd : C*D=1 := by
    dsimp [C,D]
    rw [←Matrix.mul_kronecker_mul,ts,one_mul,Matrix.one_kronecker_one]
  have dc : D*C=1 := by
    dsimp [C,D]
    rw [←Matrix.mul_kronecker_mul,st,one_mul,Matrix.one_kronecker_one]
  have xy : X*C=C*Y := by
    dsimp [X,Y,C]
    rw [Matrix.add_mul,Matrix.mul_add]
    simp only [←Matrix.mul_kronecker_mul,Matrix.one_mul,Matrix.mul_one,intertwine,r]
  have he : X=C*Y*D := by rw [←xy,Matrix.mul_assoc,cd,mul_one]
  have hf : Y=D*(X*C) := by rw [xy,←Matrix.mul_assoc,dc,one_mul]
  have ranks : X.rank=Y.rank := le_antisymm
    ((congrArg Matrix.rank he).le.trans ((Matrix.rank_mul_le_left _ _).trans (Matrix.rank_mul_le_right _ _)))
    ((congrArg Matrix.rank hf).le.trans ((Matrix.rank_mul_le_right _ _).trans (Matrix.rank_mul_le_left _ _)))
  let e := exchange ι r
  have block : Y.submatrix e e = (Matrix.fromBlocks A B 0 A) ⊗ₖ (1 : Matrix (Fin r) (Fin r) K) := by
    ext ⟨(i|i),j⟩ ⟨(k|k),l⟩ <;> simp [Y,e,exchange,jordanPairs,Matrix.one_apply]
  change X.rank=_
  rw [ranks,←Matrix.rank_submatrix Y e e,block,rank_kronecker_one]

end ButsonTowers.UnrealRank
