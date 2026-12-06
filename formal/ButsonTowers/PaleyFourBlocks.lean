import ButsonTowers.PaleyConferenceBlocks
import ButsonTowers.SkewPaleyField
import Mathlib.FieldTheory.Finite.GaloisField
import Mathlib.Algebra.IsPrimePow

namespace ButsonTowers.DensityNegacyclic
open Polynomial

/-- Delsarte, Goethals and Seidel, Corollary 7.2, for the conference matrix
of the projective points (1,0) and (x,1). The premise concerns C alone. -/
def ClassicalPaleyConference : Prop :=
  ∀ (F : Type) [Field F] [Fintype F] [DecidableEq F], Fintype.card F % 4=3 →
    Nonempty (ConferenceNormalForm ((Fintype.card F+1)/4) (SkewPaleyField.conference F))

/-- The displayed signed equivalence acts on the specific field Paley matrix.
Every one of its sixteen resulting blocks is a polynomial in the same shift. -/
theorem paley_four_blocks (external : ClassicalPaleyConference)
    (F : Type) [Field F] [Fintype F] [DecidableEq F] (hq : Fintype.card F % 4=3) :
    let s := (Fintype.card F+1)/4
    ∃ (row col : Fin 4 × Fin s ≃ Option F) (a b : Fin 4 × Fin s → ℚ),
      (∀ i, a i=1 ∨ a i= -1) ∧ (∀ i, b i=1 ∨ b i= -1) ∧
      ∀ i j : Fin 4, ∃ f : ℚ[X], ∀ x y : Fin s,
        a (i,x)*b (j,y)*(1+SkewPaleyField.conference F) (row (i,x)) (col (j,y)) =
          aeval (shift s) f x y := by
  let s := (Fintype.card F+1)/4
  letI : NeZero s := ⟨by dsimp [s]; omega⟩
  obtain ⟨e⟩ := external F hq
  let lab := (fourIndex s).trans (parity (2*s))
  refine ⟨lab.trans e.row,lab.trans e.col,e.a ∘ lab,e.b ∘ lab,
    fun i => e.a_sign _,fun i => e.b_sign _,?_⟩
  intro i j
  obtain ⟨f,hf⟩ := e.sixteen_polynomials (SkewPaleyField.skew F hq)
    (SkewPaleyField.off_diagonal F) (SkewPaleyField.hadamard F hq) i j
  refine ⟨f,fun x y => ?_⟩
  exact (e.transformed_entry (SkewPaleyField.off_diagonal F) (lab (i,x)) (lab (j,y))).symm.trans
    (congrArg (fun M : Matrix (Fin s) (Fin s) ℚ => M x y) hf)

/-- The four-block Paley presentation supplies the same general G-family
orders as the independent route through negaperiodic Golay words. -/
theorem G_t_from_paley (external : ClassicalPaleyConference)
    {t q : ℕ} [NeZero t] (hq : IsPrimePow q) (residue : q%4=3)
    (b : Fin 4 → ZMod t → ℚ)
    (corr : ∀ v, (∑ i, ∑ x, b i x*b i (x+v))=if v=0 then (t:ℚ) else 0)
    (partition : ∀ x, ∃ i, (b i x=1 ∨ b i x= -1) ∧ ∀ j, j≠i → b j x=0) :
    HadamardExists (t*(q+1)) := by
  classical
  obtain ⟨p,k,hp,hk,hpk⟩ := (isPrimePow_nat_iff _).mp hq
  letI : Fact p.Prime := ⟨hp⟩
  let F := GaloisField p k
  letI : Fintype F := Fintype.ofFinite F
  have card : Fintype.card F=q :=
    (Nat.card_eq_fintype_card.symm.trans (GaloisField.card p k hk.ne')).trans hpk
  have hF : Fintype.card F%4=3 := card ▸ residue
  let s := (Fintype.card F+1)/4
  have pos : 0<s := by dsimp [s]; omega
  letI : Nonempty (Fin s) := ⟨⟨0,pos⟩⟩
  letI : NeZero s := ⟨pos.ne'⟩
  obtain ⟨e⟩ := external F hF
  let two : TwoN s := e.toTwoN (SkewPaleyField.skew F hF) (SkewPaleyField.off_diagonal F)
    (SkewPaleyField.hadamard F hF)
  have H := PeriodicBlockSubstitution.from_t b corr partition (four_blocks two)
  simp only [Fintype.card_fin] at H
  have width : 4*s=q+1 := by dsimp [s]; omega
  rwa [Nat.mul_comm 4 t,Nat.mul_assoc,width] at H

end ButsonTowers.DensityNegacyclic
