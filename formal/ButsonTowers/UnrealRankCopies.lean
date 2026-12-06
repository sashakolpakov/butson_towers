import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Algebra.Field.ZMod

namespace ButsonTowers.UnrealRank
open scoped Kronecker

/-- The image splits into one independent copy of the image of A for
each identity coordinate, even when the number of copies is zero. -/
theorem rank_kronecker_one {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι (ZMod 3)) (r : ℕ) :
    (A ⊗ₖ (1 : Matrix (Fin r) (Fin r) (ZMod 3))).rank = r*A.rank := by
  classical
  letI : Fact (Nat.Prime 3) := ⟨by decide⟩
  let T := A ⊗ₖ (1 : Matrix (Fin r) (Fin r) (ZMod 3))
  have slice (v : ι × Fin r → ZMod 3) (i : ι) (k : Fin r) :
      T.mulVecLin v (i,k)=A.mulVecLin (fun j=> v (j,k)) i := by
    change (∑ p : ι × Fin r, A i p.1*(1 : Matrix (Fin r) (Fin r) (ZMod 3)) k p.2*v p)=_
    rw [Fintype.sum_prod_type]
    simp [Matrix.mulVecLin_apply,Matrix.mulVec,dotProduct,Matrix.one_apply,mul_ite,ite_mul]
  let R := LinearMap.range A.mulVecLin
  let D := LinearMap.range T.mulVecLin
  let L : D →ₗ[ZMod 3] (Fin r → R) := {
    toFun := fun v k => ⟨fun i=>v.val (i,k),by
      obtain ⟨x,hx⟩ := v.property
      refine ⟨fun j=>x (j,k),?_⟩
      funext i
      exact (slice x i k).symm.trans (congrFun hx (i,k))⟩
    map_add' := fun _ _ => rfl
    map_smul' := fun _ _ => rfl }
  have bij : Function.Bijective L := by
    constructor
    · intro x y h
      apply Subtype.ext
      funext ⟨i,k⟩
      exact congrArg (fun v:R=>v.val i) (congrFun h k)
    · intro y
      choose x hx using fun k=>(y k).property
      let v := fun p : ι×Fin r => x p.2 p.1
      refine ⟨⟨T.mulVecLin v,⟨v,rfl⟩⟩,?_⟩
      funext k
      apply Subtype.ext
      funext i
      change T.mulVecLin v (i,k)=(y k).val i
      rw [slice]
      exact congrFun (hx k) i
  have dims := (LinearEquiv.ofBijective L bij).finrank_eq
  change Module.finrank (ZMod 3) D=r*Module.finrank (ZMod 3) R
  simpa [Module.finrank_pi_fintype] using dims

end ButsonTowers.UnrealRank
