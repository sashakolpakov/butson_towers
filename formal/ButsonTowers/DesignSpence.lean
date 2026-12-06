import ButsonTowers.FieldSpence

namespace ButsonTowers

/-- In the density manuscript the first family needs only a full four-variable
orthogonal design. Its coefficients need not come from periodic sequences. -/
theorem design_spence {ι : Type} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    {t : ℕ} (X : Fin 4 → Matrix ι ι ℚ)
    (hnorm : ∀ i, X i * (X i).transpose = (t : ℚ) • 1)
    (hcross : ∀ i j, i ≠ j → X i * (X j).transpose + X j * (X i).transpose = 0)
    (hpart : SignedPartition X) (hwidth : Fintype.card ι = 4*t)
    {q : ℕ} (hq : IsPrimePow q) (hm : q%4=1) (r : ℕ) :
    HadamardExists (2*t*(q+1)*q^r) := by
  classical
  obtain ⟨p, e, hp, he, hpe⟩ := (isPrimePow_nat_iff _).mp hq
  letI : Fact p.Prime := ⟨hp⟩
  let F := GaloisField p e
  letI : Fintype F := Fintype.ofFinite F
  have hc : Fintype.card F = q :=
    (Nat.card_eq_fintype_card.symm.trans (GaloisField.card p e he.ne')).trans hpe
  have hchar : ringChar F ≠ 2 := fun h => by
    have hh := FiniteField.even_card_of_char_two h
    omega
  obtain ⟨d, hd⟩ := quadraticChar_exists_neg_one hchar
  letI : Nonempty (QuadraticStarter.Rep F) := ⟨⟨0, by simp⟩⟩
  have hw := QuadraticStarter.twice_card d hd
  have hh := SpenceMatrix.family_hadamard X t hnorm hcross hpart hwidth
    (QuadraticStarter.repeated d) _ (QuadraticStarter.repeated_strong (hc ▸ hm) d hd)
    (quadraticChar_isPaley F (hc ▸ hm)) hw r
  apply hadamard_exists_of_card _ hh
  rw [Fintype.card_prod, SpenceMatrix.family_card, hwidth, hc, ← hc, ← hw]
  ring

end ButsonTowers
