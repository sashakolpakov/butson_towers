import ButsonTowers.ScalarFrame

namespace ButsonTowers.PairedDesign

/-- The second index records the two members of a row or column pair.
For a tile of four signs, product minus one is equivalent to orthogonal rows. -/
def Paired {K : Type*} [Fintype K] [DecidableEq K]
    (H : Matrix (K × Fin 2) (K × Fin 2) ℚ) : Prop :=
  IsHadamard H ∧ ∀ r c : K,
    H (r,0) (c,0) * H (r,0) (c,1) * H (r,1) (c,0) * H (r,1) (c,1) = -1

end ButsonTowers.PairedDesign
