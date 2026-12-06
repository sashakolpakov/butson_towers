import ButsonTowers.ShortIntervalCliffordTriple
import ButsonTowers.ShortIntervalCliffordWords

namespace ButsonTowers.ShortIntervalClifford

/-- Two commuting families of symmetric flat generators at every label count,
with pairwise anticommutation inside each family. -/
noncomputable def families (k : ℕ) : Families k (16^(2*k)) :=
  familiesOfTriple ⟨E,signE,symE,sqE⟩ ⟨F,signF,symF,sqF⟩ ⟨G,signG,symG,sqG⟩
    mulEF mulEG mulFG k

end ButsonTowers.ShortIntervalClifford
