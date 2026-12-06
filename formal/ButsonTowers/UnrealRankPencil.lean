import ButsonTowers.UnrealRankMinor
import ButsonTowers.UnrealRankBound

namespace ButsonTowers.UnrealRank
namespace Minor
open scoped Kronecker
variable {i j k σ : Type} [Fintype i] [Fintype j] [Fintype k] [Fintype σ]
variable [DecidableEq i] [DecidableEq j] [DecidableEq k] [DecidableEq σ]

def pencil (A B : Matrix i j F) (T : Matrix σ σ F) :=
  A ⊗ₖ (1 : Matrix σ σ F) + B ⊗ₖ T

omit [Fintype i] [Fintype k] [DecidableEq i] [DecidableEq j] [DecidableEq k] in
private theorem pencil_mul (A B : Matrix i j F) (C D : Matrix j k F) (T : Matrix σ σ F) :
    pencil A B T * pencil C D T =
      (A*C) ⊗ₖ (1 : Matrix σ σ F) + (A*D+B*C) ⊗ₖ T + (B*D) ⊗ₖ (T*T) := by
  simp only [pencil,Matrix.mul_add,Matrix.add_mul,←Matrix.mul_kronecker_mul,
    Matrix.one_mul,Matrix.mul_one,Matrix.add_kronecker]
  abel

private theorem target_factor (T : Matrix σ σ F) :
    pencil u0 u1 T * pencil v0 v1 T = pencil m0 m1 T := by
  rw [pencil_mul,fac00,fac01,fac11,Matrix.zero_kronecker,add_zero,pencil]

private theorem minor_inverse (T : Matrix σ σ F) :
    (pencil l0 l1 T + l2 ⊗ₖ (T*T)) * pencil (sampled u0) (sampled u1) T=1 := by
  rw [Matrix.add_mul,pencil_mul]
  simp only [pencil,Matrix.mul_add,←Matrix.mul_kronecker_mul,Matrix.mul_one,inv0,inv1,
    Matrix.one_kronecker_one,Matrix.zero_kronecker,add_zero,inv3,Matrix.zero_kronecker]
  rw [show ∀ (a b c : Matrix (S×σ) (S×σ) F), (a+b)+c=a+(b+c) by intros; abel,
    ←Matrix.add_kronecker,inv2,Matrix.zero_kronecker,add_zero]

private theorem minor_eq (T : Matrix σ σ F) :
    (pencil m0 m1 T).submatrix (Prod.map row id) (Prod.map column id) =
      pencil (sampled u0) (sampled u1) T := by
  rw [←target_factor,←Matrix.submatrix_mul_equiv _ _ _ (.refl _) _]
  change pencil (sampled u0) (sampled u1) T * pencil
    (v0.submatrix id column) (v1.submatrix id column) T = _
  simp only [columns0,columns1,pencil,Matrix.one_kronecker_one,Matrix.zero_kronecker,add_zero,Matrix.mul_one]

/-- A pencil identity in a matrix parameter. The rank is 15 per seed
coordinate, irrespective of that matrix parameter. -/
theorem pencil_rank (T : Matrix σ σ F) :
    (pencil m0 m1 T).rank = 15*Fintype.card σ := by
  apply Nat.le_antisymm
  · rw [←target_factor]
    exact (Matrix.rank_mul_le_left _ _).trans (by simpa [Fintype.card_prod,S] using
      (pencil u0 u1 T).rank_le_card_width)
  · have le := Matrix.rank_mul_le_right (pencil l0 l1 T+l2 ⊗ₖ (T*T))
      (pencil (sampled u0) (sampled u1) T)
    rw [minor_inverse,Matrix.rank_one,←minor_eq] at le
    simpa [Fintype.card_prod,S] using le.trans
      (Matrix.rank_submatrix_le (pencil m0 m1 T) (Prod.map row id) (Prod.map column id))

abbrev Seed := Matrix (Fin 13) (Fin 13) F
def A0 : Seed := Data.unreal13AInt.map (Int.cast : ℤ → F)
def B0 : Seed := Data.unreal13BInt.map (Int.cast : ℤ → F)

private theorem seed_invertible : A0*A0.transpose=1 ∧ A0.transpose*A0=1 := by decide +kernel

/-- The 702-dimensional ternary source, before the common frame is applied. -/
theorem source_rank : (m0 ⊗ₖ A0 + m1 ⊗ₖ B0).rank=195 := by
  let T := A0.transpose*B0
  let P := (1 : Matrix D D F) ⊗ₖ A0
  let Q := (1 : Matrix D D F) ⊗ₖ A0.transpose
  have fact : P*pencil m0 m1 T=m0 ⊗ₖ A0+m1 ⊗ₖ B0 := by
    simp only [P,T,pencil,Matrix.mul_add,←Matrix.mul_kronecker_mul,Matrix.one_mul,
      Matrix.mul_one,←Matrix.mul_assoc,seed_invertible.1,Matrix.one_mul]
  have qi : Q*P=1 := by
    dsimp only [Q,P]
    rw [←Matrix.mul_kronecker_mul,seed_invertible.2,Matrix.one_mul,Matrix.one_kronecker_one]
  have l := Matrix.rank_mul_le_right Q (P*pencil m0 m1 T)
  rw [←Matrix.mul_assoc,qi,Matrix.one_mul] at l
  rw [←fact,le_antisymm (Matrix.rank_mul_le_right P _) l,pencil_rank]
  decide

end Minor
end ButsonTowers.UnrealRank
