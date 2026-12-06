import ButsonTowers.QuadraticStarter
import ButsonTowers.Construction
import Mathlib.FieldTheory.Finite.GaloisField
import Mathlib.Algebra.IsPrimePow

namespace ButsonTowers
open scoped BigOperators

namespace QuadraticStarter

/-- Stage zero has two equal sign matrices, as required by the paired design. -/
theorem repeated_amicable {F : Type} [Field F] [Fintype F] [DecidableEq F]
    (hm : Fintype.card F % 4 = 1) {d : F} (hd : quadraticChar F d = -1) :
    AmicableQuad (repeated d) (4 * (Fintype.card (Rep F) : ℚ)) ∧
      repeated d 0 = repeated d 1 := by
  exact ⟨SpenceMatrix.family_amicable (repeated d) _ (repeated_strong hm d hd)
    (quadraticChar_isPaley F hm) (twice_card d hd) 0, rfl⟩

end QuadraticStarter

/-- Combining an arbitrary T source of length p with a finite field supplies
every stage, including the Paley II order 2(q+1) when p=1 and r=0. -/
theorem field_spence_from_t {p : ℕ} [NeZero p] (b : Fin 4 → ZMod p → ℚ)
    (hcorr : ∀ s, (∑ i, ∑ x, b i x * b i (x+s)) = if s=0 then (p : ℚ) else 0)
    (honehot : ∀ x, ∃ c, (b c x=1 ∨ b c x= -1) ∧ ∀ j, j≠c → b j x=0)
    (F : Type) [Field F] [Fintype F] [DecidableEq F] (hm : Fintype.card F % 4 = 1)
    (r : ℕ) : HadamardExists (2*p*(Fintype.card F + 1)*(Fintype.card F)^r) := by
  have hchar : ringChar F ≠ 2 := fun h => by
    have he := FiniteField.even_card_of_char_two h
    omega
  obtain ⟨d, hd⟩ := quadraticChar_exists_neg_one hchar
  letI : Nonempty (QuadraticStarter.Rep F) := ⟨⟨0, by simp⟩⟩
  have hw := QuadraticStarter.twice_card d hd
  have h := spence_exists_from_t b hcorr honehot (QuadraticStarter.repeated d) _
    (QuadraticStarter.repeated_strong hm d hd) (quadraticChar_isPaley F hm) hw r
  rw [← hw]
  convert h using 1
  ring

/-- Prime-power form of the field theorem, with the finite-field model constructed in Lean. -/
theorem prime_power_spence_from_t {p : ℕ} [NeZero p] (b : Fin 4 → ZMod p → ℚ)
    (hcorr : ∀ s, (∑ i, ∑ x, b i x * b i (x+s)) = if s=0 then (p : ℚ) else 0)
    (honehot : ∀ x, ∃ c, (b c x=1 ∨ b c x= -1) ∧ ∀ j, j≠c → b j x=0)
    {q : ℕ} (hq : IsPrimePow q) (hmod : q % 4 = 1) (r : ℕ) :
    HadamardExists (2*p*(q+1)*q^r) := by
  classical
  obtain ⟨prime, e, hp, he, hpe⟩ := (isPrimePow_nat_iff _).mp hq
  letI : Fact prime.Prime := ⟨hp⟩
  let F := GaloisField prime e
  letI : Fintype F := Fintype.ofFinite F
  have hcard : Fintype.card F = q :=
    (Nat.card_eq_fintype_card.symm.trans (GaloisField.card prime e he.ne')).trans hpe
  have hmodF : Fintype.card F % 4 = 1 := hcard ▸ hmod
  have h := field_spence_from_t b hcorr honehot F hmodF r
  simpa only [hcard] using h

end ButsonTowers
