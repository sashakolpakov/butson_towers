import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.Basis.VectorSpace
namespace ButsonTowers.UnrealRank
theorem rank_factorization {ι : Type*} [Fintype ι] [DecidableEq ι]
    (Y : Matrix ι ι (ZMod 3)) :
    ∃ (U : Matrix ι (Fin Y.rank) (ZMod 3)) (V : Matrix (Fin Y.rank) ι (ZMod 3)), U*V=Y := by
  classical
  letI : Fact (Nat.Prime 3) := ⟨by decide⟩
  let R := LinearMap.range Y.mulVecLin
  let b := Module.finBasis (ZMod 3) R
  let e : R ≃ₗ[ZMod 3] (Fin Y.rank → ZMod 3) := b.equivFun
  let u := R.subtype.comp e.symm.toLinearMap
  let v := e.toLinearMap.comp Y.mulVecLin.rangeRestrict
  refine ⟨LinearMap.toMatrix' u,LinearMap.toMatrix' v,?_⟩
  rw [←LinearMap.toMatrix'_comp]
  have h : u.comp v = Matrix.toLin' Y := by
    apply LinearMap.ext
    intro x
    change ((e.symm (e (Y.mulVecLin.rangeRestrict x)) : R) : ι → ZMod 3)=_
    rw [e.symm_apply_apply]; rfl
  rw [h,LinearMap.toMatrix'_toLin']
end ButsonTowers.UnrealRank
