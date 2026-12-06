import ButsonTowers.UnrealRankPencil
import ButsonTowers.UnrealRankRepresentative

namespace ButsonTowers.UnrealRank
open scoped Kronecker

abbrev SourceIndex := Axis×Fin 13

def sourceA : Matrix SourceIndex SourceIndex F := raw 0 ⊗ₖ Minor.A0 + raw 1 ⊗ₖ Minor.B0
def sourceB : Matrix SourceIndex SourceIndex F := raw 2 ⊗ₖ Minor.A0 + raw 3 ⊗ₖ Minor.B0

private def splitModes (ι : Type) : ι ⊕ ι ≃ Fin 2 × ι where
  toFun := Sum.elim (fun x => (0,x)) (fun x => (1,x))
  invFun := fun x => if x.1=0 then .inl x.2 else .inr x.2
  left_inv x := by rcases x with x|x <;> simp
  right_inv x := by rcases x with ⟨i,x⟩; fin_cases i <;> rfl

private def pack : SourceIndex ⊕ SourceIndex ≃ Minor.D×Fin 13 :=
  (splitModes SourceIndex).trans <|
    (Equiv.prodAssoc (Fin 2) Axis (Fin 13)).symm.trans
      (Equiv.prodCongr Minor.numbering (.refl _))

private theorem decode_number (x : Fin 2 × Axis) : Minor.decode (Minor.numbering x)=x :=
  Minor.numbering.left_inv x

/-- Rank of the literal 702×702 source action in the two ordered
dual-number coordinates. -/
theorem source_dual_rank : (Matrix.fromBlocks sourceA sourceB 0 sourceA).rank=195 := by
  have matchSource : Matrix.fromBlocks sourceA sourceB 0 sourceA =
      (Minor.m0 ⊗ₖ Minor.A0 + Minor.m1 ⊗ₖ Minor.B0).submatrix pack pack := by
    rw [Minor.binding0,Minor.binding1]
    ext i j
    rcases i with ⟨u,a⟩|⟨u,a⟩ <;> rcases j with ⟨v,b⟩|⟨v,b⟩ <;>
      simp [pack,splitModes,sourceA,sourceB,Minor.coeff,decode_number]
  rw [matchSource,Matrix.rank_submatrix,Minor.source_rank]

private theorem frame_mix : ∀ u v : F,
    ((u-v)-(u+v))/2= -v ∧ ((u-v)+(u+v))/2=u := by decide +kernel

/-- Move the trit, seed and frame coordinates into the order of the
Kronecker product; the two physical frame coefficients are -V and U. -/
theorem saved_source_form :
    (savedRepresentative.map (Int.cast : ℤ → F)).rank =
    (sourceA ⊗ₖ (-(frameV.map (Int.cast : ℤ → F))) +
     sourceB ⊗ₖ (frameU.map (Int.cast : ℤ → F))).rank := by
  let e := (Equiv.prodAssoc Axis (Fin 13) FrameIndex).symm
  let U := frameU.map (Int.cast : ℤ → F)
  let V := frameV.map (Int.cast : ℤ → F)
  have eq : savedRepresentative.map (Int.cast : ℤ → F)=
      (sourceA ⊗ₖ (-V) + sourceB ⊗ₖ U).submatrix e e := by
    rw [saved_mod]
    ext ⟨r,i,f⟩ ⟨s,j,g⟩
    obtain ⟨hx,hy⟩ := frame_mix (frameU f g : F) (frameV f g : F)
    simp only [printedEndpoint,savedP,savedQ,Matrix.map_apply,Matrix.sub_apply,Matrix.add_apply,
      Int.cast_sub,Int.cast_add,hx,hy,threeSteps_eq]
    simp [Matrix.submatrix_apply,e,sourceA,sourceB,Minor.A0,Minor.B0,U,V]
    ring
  rw [eq,Matrix.rank_submatrix]

end ButsonTowers.UnrealRank
