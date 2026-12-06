import ButsonTowers.Existence

namespace ButsonTowers.ShortIntervalClifford

/-- Two families of flat rational sign matrices. Within each family,
different labels anticommute; across the two families all labels commute. -/
structure Families (k d : ℕ) where
  P : Fin k → Matrix (Fin d) (Fin d) ℚ
  Q : Fin k → Matrix (Fin d) (Fin d) ℚ
  pSign : ∀ i, IsSignMatrix (P i)
  qSign : ∀ i, IsSignMatrix (Q i)
  pSym : ∀ i, (P i).transpose=P i
  qSym : ∀ i, (Q i).transpose=Q i
  pSq : ∀ i, P i*P i=(d:ℚ) • 1
  qSq : ∀ i, Q i*Q i=(d:ℚ) • 1
  pAnti : ∀ i j, i≠j → P i*P j= -(P j*P i)
  qAnti : ∀ i j, i≠j → Q i*Q j= -(Q j*Q i)
  cross : ∀ i j, P i*Q j=Q j*P i

end ButsonTowers.ShortIntervalClifford
