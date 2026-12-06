import ButsonTowers.UnrealRankLinear
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

namespace ButsonTowers.UnrealRank
open Matrix
local notation "K" => ZMod 3

/-- Nilpotent pairs, with the image occupying the first half. -/
def jordanPairs (r : ℕ) : Matrix (Fin r ⊕ Fin r) (Fin r ⊕ Fin r) K :=
  Matrix.fromBlocks 0 (1 : Matrix (Fin r) (Fin r) K) 0 0

theorem square_zero_frame {κ : Type*} [Fintype κ] [DecidableEq κ] (N : Matrix κ κ K)
    (sq : N*N=0) (half : 2*N.rank=Fintype.card κ) :
    ∃ (T : Matrix κ (Fin N.rank ⊕ Fin N.rank) K) (S : Matrix (Fin N.rank ⊕ Fin N.rank) κ K),
      T*S=1 ∧ S*T=1 ∧ N*T=T*jordanPairs N.rank := by
  classical
  letI : Fact (Nat.Prime 3) := ⟨by decide⟩
  let V := κ → K
  let f := N.mulVecLin
  let R := LinearMap.range f
  let r := N.rank
  have sqf : f.comp f=0 := by
    rw [←Matrix.mulVecLin_mul,sq,Matrix.mulVecLin_zero]
  have sub : R≤LinearMap.ker f := by
    rintro _ ⟨x,rfl⟩
    exact LinearMap.congr_fun sqf x
  have dim := f.finrank_range_add_finrank_ker
  rw [Module.finrank_pi] at dim
  have hr : Module.finrank K R=r := rfl
  have eqsub : R=LinearMap.ker f := Submodule.eq_of_le_of_finrank_le sub (by
    change Module.finrank K R+Module.finrank K (LinearMap.ker f)=_ at dim
    change 2*r=_ at half
    omega)
  obtain ⟨g,sectionInv⟩ := f.rangeRestrict.exists_rightInverse_of_surjective f.range_rangeRestrict
  have right (y : R) : f (g y)=(y:V) := congrArg Subtype.val (LinearMap.congr_fun sectionInv y)
  let coord : R ≃ₗ[K] (Fin r → K) := (Module.finBasis K R).equivFun
  let split := LinearEquiv.sumPiEquivProdPi K (Fin r) (Fin r) (fun _ => K)
  let u := R.subtype.comp coord.symm.toLinearMap
  let v := g.comp coord.symm.toLinearMap
  let frame := (u.coprod v).comp split.toLinearMap
  have eval (z : Fin r ⊕ Fin r → K) : frame z =
      ((coord.symm (z ∘ Sum.inl) : R) : V) + g (coord.symm (z ∘ Sum.inr)) := rfl
  have onto : Function.Surjective frame := by
    intro x
    let y : R := f.rangeRestrict x
    have k : x-g y∈R := by
      rw [eqsub]
      change f (x-g y)=0
      rw [map_sub,right]
      exact sub_self _
    let z : R := ⟨x-g y,k⟩
    refine ⟨Sum.elim (coord z) (coord y),?_⟩
    rw [eval]
    change ((coord.symm (coord z) : R) : V) + g (coord.symm (coord y))=x
    rw [coord.symm_apply_apply,coord.symm_apply_apply]
    exact sub_add_cancel x _
  have sameDim : Module.finrank K (Fin r ⊕ Fin r → K)=Module.finrank K V := by
    change Module.finrank K (Fin r ⊕ Fin r → K)=Module.finrank K (κ→K)
    simp [Module.finrank_pi,two_mul,r] at half ⊢
    exact half
  have inj := (LinearMap.injective_iff_surjective_of_finrank_eq_finrank sameDim (f:=frame)).mpr onto
  let e := LinearEquiv.ofBijective frame ⟨inj,onto⟩
  let T := LinearMap.toMatrix' e.toLinearMap
  let S := LinearMap.toMatrix' e.symm.toLinearMap
  refine ⟨T,S,?_,?_,?_⟩
  · change LinearMap.toMatrix' _*LinearMap.toMatrix' _=_
    rw [←LinearMap.toMatrix'_comp,←LinearMap.toMatrix'_id]
    congr 1
    apply LinearMap.ext
    exact e.apply_symm_apply
  · change LinearMap.toMatrix' _*LinearMap.toMatrix' _=_
    rw [←LinearMap.toMatrix'_comp,←LinearMap.toMatrix'_id]
    congr 1
    apply LinearMap.ext
    exact e.symm_apply_apply
  · apply Matrix.toLin'.injective
    rw [Matrix.toLin'_mul,Matrix.toLin'_mul]
    change _ ∘ₗ Matrix.toLin' (LinearMap.toMatrix' e.toLinearMap) =
      Matrix.toLin' (LinearMap.toMatrix' e.toLinearMap) ∘ₗ _
    rw [Matrix.toLin'_toMatrix']
    apply LinearMap.ext
    intro z
    change f (frame z)=frame ((jordanPairs r) *ᵥ z)
    have zj : (jordanPairs r) *ᵥ z = Sum.elim (z ∘ Sum.inr) 0 := by simp [jordanPairs,Matrix.fromBlocks_mulVec]
    rw [zj,eval,eval,map_add,right]
    change f ((coord.symm (z ∘ Sum.inl):R):V) + _ =
      ((coord.symm (z ∘ Sum.inr):R):V) + g (coord.symm 0)
    rw [show f ((coord.symm (z ∘ Sum.inl):R):V)=0 from sub (coord.symm (z ∘ Sum.inl)).property]
    simp

end ButsonTowers.UnrealRank
