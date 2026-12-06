import ButsonTowers.DensityNegacyclicShift
import ButsonTowers.PeriodicBlockPolynomials
import Mathlib.Data.Nat.Prime.Pow

namespace ButsonTowers.DensityNegacyclic
open Polynomial PeriodicBlockSubstitution

/-- The two-by-two negacyclic Hadamard form supplied by the classical
negaperiodic Golay construction. Each full block is a polynomial in the
signed shift of order 2s. -/
structure TwoN (s : ℕ) where
  H : Matrix (Fin 2 × Fin (2*s)) (Fin 2 × Fin (2*s)) ℚ
  gram : IsHadamard H
  polynomials : ∀ i j, ∃ p : ℚ[X], (fun a b => H (i,a) (j,b))=aeval (shift (2*s)) p

private def roles : Fin 4 ≃ Fin 2 × Fin 2 :=
  (finProdFinEquiv : Fin 2 × Fin 2 ≃ Fin (2*2)).symm

def fourIndex (s : ℕ) : Fin 4 × Fin s ≃ Fin 2 × Fin (2*s) :=
  ((Equiv.prodCongr roles (.refl _)).trans (Equiv.prodAssoc _ _ _)).trans
    (Equiv.prodCongr (.refl _) (parity s))

/-- Split the even and odd coordinates in each of the two native blocks.
The full reindexing preserves each sign and the complete row Gram. -/
noncomputable def four_blocks {s : ℕ} (h : TwoN s) : Blocks (Fin s) := by
  let H := h.H.submatrix (fourIndex s) (fourIndex s)
  have hw : IsHadamard H := hadamard_reindex _ _ h.gram
  let N := fun (i j : Fin 4) (x y : Fin s) => H (i,x) (j,y)
  apply blocksOfPolynomials (shift s) (shift_normal s) Fin.rev Fin.rev_rev (shift_reverse s)
    N (fun i j x y => hw.2.1 (i,x) (j,y)) (extract_gram H hw)
  intro i j
  obtain ⟨p,hp⟩ := h.polynomials (roles i).1 (roles j).1
  obtain ⟨f,hf⟩ := parity_polynomial s p (roles i).2 (roles j).2
  refine ⟨f,?_⟩
  ext x y
  have entry := congrArg
    (fun M : Matrix (Fin (2*s)) (Fin (2*s)) ℚ =>
      M (parity s ((roles i).2,x)) (parity s ((roles j).2,y))) hp
  exact entry.trans (congrArg (fun M : Matrix (Fin s) (Fin s) ℚ => M x y) hf)

/-- Balonin–Đoković, *Negaperiodic Golay pairs and Hadamard matrices*,
Propositions 2 and 8, using the negacyclic presentation of the Paley conference
matrix in their second Paley series. This definition records the external
input without declaring a new axiom. -/
def ClassicalTwoN : Prop :=
  ∀ q : ℕ, IsPrimePow q → q%4=3 → Nonempty (TwoN ((q+1)/4))

theorem four_blocks_of_classical (classicalSeries : ClassicalTwoN) {q : ℕ}
    (primePower : IsPrimePow q) (residue : q%4=3) :
    Nonempty (Blocks (Fin ((q+1)/4))) :=
  (classicalSeries q primePower residue).map four_blocks

end ButsonTowers.DensityNegacyclic
