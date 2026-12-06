import ButsonTowers.UnrealFrame631
import ButsonTowers.SkewRank
import Mathlib.Algebra.Field.ZMod

/-! Rank of an integral orthogonal frame with exactly one factor of three
in its Gram scale. The lower bound lifts a kernel vector and divides its
integral image by three. -/

namespace ButsonTowers.UnrealRank
open Matrix
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

omit [DecidableEq ι] in
private theorem cast_vec (U : Matrix ι ι ℤ) (X : ι → ℤ) (i : ι) :
    (((U *ᵥ X) i : ℤ) : ZMod 3) = ((U.map (Int.cast : ℤ → ZMod 3)) *ᵥ
      (fun j => (X j : ZMod 3))) i := by
  simp [Matrix.mulVec,dotProduct]

/-- With k=1 modulo three, every ternary vector in the kernel of Uᵀ
is the reduction of an integral image under U. -/
theorem lifts_kernel (U : Matrix ι ι ℤ) (k : ℤ) (hk : (k : ZMod 3)=1)
    (gram : U*U.transpose=(3*k) • 1) :
    let D := U.map (Int.cast : ℤ → ZMod 3)
    LinearMap.ker D.transpose.mulVecLin ≤ LinearMap.range D.mulVecLin := by
  classical
  dsimp only
  intro x hx
  let X : ι → ℤ := fun i => (x i).val
  have castX : (fun i => (X i : ZMod 3))=x := by
    funext i
    simp [X]
  have h0 : (U.map (Int.cast : ℤ → ZMod 3)).transpose *ᵥ x=0 := hx
  have divi (i) : (3:ℤ) ∣ (U.transpose *ᵥ X) i := by
    apply (ZMod.intCast_zmod_eq_zero_iff_dvd _ 3).mp
    rw [cast_vec,castX]
    exact congrFun h0 i
  choose Y hY using divi
  have mult : U.transpose *ᵥ X=(3:ℤ) • Y := funext hY
  have eq : (3:ℤ) • (U *ᵥ Y)=(3*k) • X := by
    rw [←Matrix.mulVec_smul,←mult,Matrix.mulVec_mulVec,gram,Matrix.smul_mulVec,Matrix.one_mulVec]
  refine ⟨fun i => (Y i : ZMod 3),?_⟩
  change U.map _ *ᵥ _ = x
  funext i
  have h := congrFun eq i
  change 3*(U *ᵥ Y) i=3*k*X i at h
  rw [mul_assoc] at h
  have h' : (U *ᵥ Y) i=k*X i := by omega
  rw [←cast_vec,h',Int.cast_mul,hk,one_mul]
  exact congrFun castX i

theorem frameU_rank_exact : (frameU.map (Int.cast : ℤ → ZMod 3)).rank=1262 := by
  letI : Fact (Nat.Prime 3) := ⟨by decide⟩
  let D := frameU.map (Int.cast : ℤ → ZMod 3)
  have inside := lifts_kernel frameU 631 (by decide) (by
    simpa only [show (3:ℤ)*631=1893 by decide,←Nat.cast_ofNat (R:=ℤ) (n:=1893),
      Nat.cast_smul_eq_nsmul] using frameU_gram)
  have le := Submodule.finrank_mono inside
  change Module.finrank (ZMod 3) (LinearMap.ker D.transpose.mulVecLin) ≤ D.rank at le
  have ker := D.transpose.mulVecLin.finrank_range_add_finrank_ker
  rw [Module.finrank_pi] at ker
  change D.transpose.rank + _ = _ at ker
  rw [Matrix.rank_transpose] at ker
  have iso : D*D.transpose=0 := frameU_gram_mod_three
  have up := Matrix.rank_add_rank_le_card_of_mul_eq_zero iso
  rw [Matrix.rank_transpose] at up
  have card : Fintype.card FrameIndex=2524 := by simp [FrameIndex,Fintype.card_prod,ZMod.card]
  rw [card] at ker up
  change D.rank=1262
  omega

end ButsonTowers.UnrealRank
