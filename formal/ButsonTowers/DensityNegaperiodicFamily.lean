import ButsonTowers.DensityNegaperiodicPair
import ButsonTowers.PeriodicBlockSubstitution

namespace ButsonTowers.DensityNegacyclic

/-- Substitution at a single parameter only requires the two actual words. -/
theorem G_t_of_pair {t q : ℕ} [NeZero t] (residue : q%4=3)
    (words : NGPair (2*((q+1)/4))) (b : Fin 4 → ZMod t → ℚ)
    (corr : ∀ s, (∑ i, ∑ x, b i x*b i (x+s))=if s=0 then (t:ℚ) else 0)
    (partition : ∀ x, ∃ k, (b k x=1 ∨ b k x= -1) ∧ ∀ l, l≠k → b l x=0) :
    HadamardExists (t*(q+1)) := by
  have pos : 0<(q+1)/4 := by omega
  letI : Nonempty (Fin ((q+1)/4)) := ⟨⟨0,pos⟩⟩
  letI : NeZero ((q+1)/4) := ⟨pos.ne'⟩
  have h := PeriodicBlockSubstitution.from_t b corr partition (four_blocks (twoN_of_pair words))
  simp only [Fintype.card_fin] at h
  rwa [Nat.mul_comm 4 t,Nat.mul_assoc,show 4*((q+1)/4)=q+1 by omega] at h

/-- The G_t family from any supplied quadruple of periodic T-matrix words.
The sole uniform existence input is the classical negaperiodic Golay pair
at length (q+1)/2. -/
theorem G_t (external : ClassicalNG) {t q : ℕ} [NeZero t]
    (primePower : IsPrimePow q) (residue : q%4=3) (b : Fin 4 → ZMod t → ℚ)
    (corr : ∀ s, (∑ i, ∑ x, b i x*b i (x+s))=if s=0 then (t:ℚ) else 0)
    (partition : ∀ x, ∃ k, (b k x=1 ∨ b k x= -1) ∧ ∀ l, l≠k → b l x=0) :
    HadamardExists (t*(q+1)) := by
  obtain ⟨words⟩ := external q primePower residue
  exact G_t_of_pair residue words b corr partition

end ButsonTowers.DensityNegacyclic
