import ButsonTowers.UnrealRankFrameExact
import Mathlib.LinearAlgebra.Matrix.Kronecker

namespace ButsonTowers.UnrealRank
open scoped Kronecker
set_option maxRecDepth 20000
private abbrev K := ZMod 3
private abbrev U := frameU.map (Int.cast : ℤ → K)
private abbrev V := frameV.map (Int.cast : ℤ → K)

def frameNilpotent : Matrix FrameIndex FrameIndex (ZMod 3) := -U * V.transpose

private theorem vu : V.transpose * V = 1 := (Matrix.mul_eq_one_comm_of_equiv (A:=V) (B:=V.transpose) (Equiv.refl FrameIndex)).mp frameV_gram_mod_three

private theorem rank_right {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ]
    (A : Matrix ι κ K) (B D : Matrix κ κ K) (h : B*D=1) : (A*B).rank = A.rank := by
  apply le_antisymm (Matrix.rank_mul_le_left _ _)
  calc A.rank = ((A*B)*D).rank := by rw [Matrix.mul_assoc, h, Matrix.mul_one]
       _ ≤ _ := Matrix.rank_mul_le_left _ _

theorem frameNilpotent_square : frameNilpotent * frameNilpotent = 0 := by
  have same : frameNilpotent = V * U.transpose := by
    change -U * V.transpose = V * U.transpose
    rw [neg_mul]
    calc
      _ = (U * V.transpose + V * U.transpose) - (U * V.transpose) := by rw [frame_cross_mod_three]; abel
      _ = _ := by abel
  conv_lhs => rhs; rw [same]
  change (-U*V.transpose)*(V*U.transpose)=0
  rw [← Matrix.mul_assoc, Matrix.mul_assoc (-U), vu, Matrix.mul_one, neg_mul, frameU_gram_mod_three, neg_zero]

theorem frameNilpotent_rank : frameNilpotent.rank = 1262 := by
  change (-U*V.transpose).rank = _
  rw [neg_mul, ← mul_neg]
  exact (rank_right U (-V.transpose) (-V) (by rw [neg_mul_neg, vu])).trans frameU_rank_exact

theorem rank_frame_factor {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A B : Matrix ι ι (ZMod 3)) :
    (A ⊗ₖ (-V) + B ⊗ₖ U).rank = (A ⊗ₖ (1 : Matrix FrameIndex FrameIndex K) + B ⊗ₖ frameNilpotent).rank := by
  let D := (1 : Matrix ι ι K) ⊗ₖ (-V)
  let E := (1 : Matrix ι ι K) ⊗ₖ (-V.transpose)
  have he : D*E=1 := by
    change ((1 : Matrix ι ι K) ⊗ₖ (-V))*((1 : Matrix ι ι K) ⊗ₖ (-V.transpose))=1
    rw [← Matrix.mul_kronecker_mul, Matrix.one_mul, neg_mul_neg, frameV_gram_mod_three, Matrix.one_kronecker_one]
  have hfactor : frameNilpotent * (-V) = U := by
    change (-U*V.transpose)*(-V) = U
    rw [Matrix.mul_assoc, mul_neg, vu, neg_mul_neg, Matrix.mul_one]
  refine Eq.trans ?_ (rank_right (A ⊗ₖ 1+B ⊗ₖ frameNilpotent) D E he)
  congr 1
  dsimp only [D]
  rw [add_mul, ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul,
    hfactor, Matrix.one_mul, Matrix.mul_one, Matrix.mul_one]

end ButsonTowers.UnrealRank
