import ButsonTowers.ShortIntervalSymmetricCirculants

namespace ButsonTowers.ShortIntervalSymmetric
noncomputable section
open GroupAlgebra
variable {k : ℕ} {E G : Type} [AddCommGroup E] [Fintype E] [DecidableEq E]
  [AddCommGroup G] [Fintype G] [DecidableEq G]

private def slice (labels : E ≃ Fin k) (b : Fin k → G → ℚ) (i : Fin k) (x : E×G) : ℚ :=
  if labels x.1=i then b i x.2 else 0

/-- The first coordinate selects exactly one word. It has exponent two, so
negation selects the same word. Translation by a nonzero first coordinate
makes the summands in every self-correlation vanish. -/
def fromWords (labels : E ≃ Fin k) (neg : ∀ x : E, -x=x) (b : Fin k → G → ℚ)
    (signs : ∀ i t, b i t=1 ∨ b i t= -1)
    (corr : ∀ a, (∑ i, ∑ t, b i t*b i (t+a))=
        if a=0 then (k:ℚ)*Fintype.card G else 0) : Reflected k (E×G) := by
  apply reflectedPartition (slice labels b)
  · rintro ⟨u,t⟩
    refine ⟨labels u,by simpa [slice] using signs (labels u) t,?_,?_⟩
    · simpa [slice,neg] using signs (labels u) (-t)
    · intro j h
      simp [slice,neg,h.symm]
  · apply sum_regular_gram
    rintro ⟨u,t⟩
    by_cases hu : u=0
    · subst u
      have one (i : Fin k) : (∑ x : E×G, slice labels b i x * slice labels b i (x+(0,t))) =
          ∑ x : G, b i x*b i (x+t) := by
        rw [Fintype.sum_prod_type]
        rw [Finset.sum_eq_single (labels.symm i)]
        · simp [slice]
        · intro j _ ne
          have eq : labels j≠i := fun h => ne (labels.injective (h.trans (labels.apply_symm_apply i).symm))
          simp [slice,eq]
        · simp
      simp only [one,corr]
      have card : Fintype.card E=k := (Fintype.card_congr labels).trans (Fintype.card_fin _)
      by_cases ht : t=0 <;> simp [ht,card,Prod.ext_iff]
    · have zero (i : Fin k) (x : E×G) : slice labels b i x*slice labels b i (x+(u,t))=0 := by
        by_cases hit : labels x.1=i
        · have miss : labels (x.1+u)≠i := by
            intro e
            have eq := labels.injective (e.trans hit.symm)
            exact hu (add_eq_left.mp eq)
          simp [slice,hit,miss]
        · simp [slice,hit]
      simp [zero,hu,Prod.ext_iff]

end
end ButsonTowers.ShortIntervalSymmetric
