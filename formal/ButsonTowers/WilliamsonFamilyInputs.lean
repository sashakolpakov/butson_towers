import ButsonTowers.WilliamsonProductData
import ButsonTowers.SpenceListProducts
import Mathlib.LinearAlgebra.Matrix.Reindex

namespace ButsonTowers

namespace WilliamsonProduct

/-- Relabel rows and columns together, keeping the four coefficient matrices. -/
noncomputable def Quad.transport {ι κ : Type} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] (A : Quad ι) (e : ι ≃ κ) : Quad κ := by
  let R := Matrix.reindexAlgEquiv ℚ ℚ e
  have tr (M : Matrix ι ι ℚ) : (R M).transpose = R M.transpose := rfl
  refine ⟨fun i => R (A.val i),?_,?_,?_,?_⟩
  · exact fun i r s => A.signs i (e.symm r) (e.symm s)
  · intro i
    rw [tr,A.symmetric]
  · intro i j
    rw [← map_mul,← map_mul,A.commute i j]
  · simp_rw [tr,← map_mul]
    rw [←map_sum,A.norm,map_smul,map_one,Fintype.card_congr e]

/-- Every stage of a strong Spence recurrence retains the symmetric
commuting quadruple on the stage's actual Cartesian row index. -/
noncomputable def spenceQuad {ι κ : Type} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
    (A : Fin 4 → Matrix ι ι ℚ) (Q : Matrix κ κ ℚ)
    (starter : SpenceMatrix.Strong (Fintype.card κ) 0 A) (paley : SpenceMatrix.IsPaley Q)
    (card : 2*Fintype.card ι=Fintype.card κ+1) (r : ℕ) :
    Quad (SpenceMatrix.FamilyIndex ι κ r) := by
  have h := SpenceMatrix.family_strong A Q starter paley r
  exact ⟨SpenceMatrix.family A Q r,h.sign,h.symmetric,h.commute,
    SpenceMatrix.family_norm A Q starter paley card r⟩

end WilliamsonProduct

namespace MultiplicativeOrders

/-- A prime-power input supplies a Williamson quadruple of the precise
Spence width even before a fixed design is substituted. -/
theorem SpenceChoice.quad (c : SpenceChoice) : Nonempty (WilliamsonProduct.Quad (Fin c.width)) := by
  classical
  obtain ⟨p,e,prime,epos,pe⟩ := (isPrimePow_nat_iff _).mp c.primePower
  letI : Fact p.Prime := ⟨prime⟩
  let F := GaloisField p e
  letI : Fintype F := Fintype.ofFinite F
  have card : Fintype.card F=c.q :=
    (Nat.card_eq_fintype_card.symm.trans (GaloisField.card p e epos.ne')).trans pe
  have residue : Fintype.card F%4=1 := card ▸ c.residue
  have charOdd : ringChar F ≠ 2 := fun h => by
    have := FiniteField.even_card_of_char_two h
    omega
  obtain ⟨d,hd⟩ := quadraticChar_exists_neg_one charOdd
  have twice := QuadraticStarter.twice_card d hd
  have half : Fintype.card (QuadraticStarter.Rep F)=(c.q+1)/2 := by omega
  let A := WilliamsonProduct.spenceQuad _ _ (QuadraticStarter.repeated_strong residue d hd)
    (quadraticChar_isPaley F residue) twice c.stage
  have size : Fintype.card (SpenceMatrix.FamilyIndex (QuadraticStarter.Rep F) F c.stage)=c.width := by
    rw [SpenceMatrix.family_card,half,card]
    rfl
  exact ⟨A.transport (Fintype.equivFinOfCardEq size)⟩

end MultiplicativeOrders
end ButsonTowers
