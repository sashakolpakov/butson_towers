import ButsonTowers.OrthogonalSubstitution

namespace ButsonTowers.WilliamsonProduct

/-- The source structure required by the symmetric Williamson product. -/
structure Quad (ι : Type) [Fintype ι] [DecidableEq ι] where
  val : Fin 4 → Matrix ι ι ℚ
  signs : ∀i, IsSignMatrix (val i)
  symmetric : ∀i, (val i).transpose=val i
  commute : ∀i j, val i*val j=val j*val i
  norm : (∑i, val i*(val i).transpose)=(4*(Fintype.card ι:ℚ)) • 1

theorem Quad.amicable {ι : Type} [Fintype ι] [DecidableEq ι] (A : Quad ι) :
    AmicableQuad A.val (4*(Fintype.card ι:ℚ)) :=
  ⟨A.signs,fun i j => by rw [A.symmetric,A.symmetric,A.commute],A.norm⟩

end ButsonTowers.WilliamsonProduct
