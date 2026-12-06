import ButsonTowers.PeriodicBlockData
import Mathlib.Algebra.Polynomial.AlgebraMap

namespace ButsonTowers.PeriodicBlockSubstitution
open Polynomial

variable {κ : Type} [Fintype κ] [DecidableEq κ]

private theorem semiconj_eval (T X Y : Matrix κ κ ℚ) (h : SemiconjBy T X Y)
    (p : Polynomial ℚ) : SemiconjBy T (aeval X p) (aeval Y p) := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq =>
    simp only [map_add]
    exact hp.add_right hq
  | monomial n a =>
    rw [aeval_monomial,aeval_monomial]
    have hc : SemiconjBy T (algebraMap ℚ _ a) (algebraMap ℚ _ a) := (Algebra.commutes a T).symm
    exact hc.mul_right (h.pow_right n)

theorem transpose_eval (X : Matrix κ κ ℚ) (p : Polynomial ℚ) :
    (aeval X p).transpose=aeval X.transpose p := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq => simp only [map_add, Matrix.transpose_add,hp,hq]
  | monomial n a =>
    simp only [aeval_monomial, Algebra.algebraMap_eq_smul_one, Matrix.smul_mul, one_mul,
      Matrix.transpose_smul,Matrix.transpose_pow]

/-- Polynomial membership in one normal generator supplies the block
commutators and transfers the reversal from the generator to every block. -/
def blocksOfPolynomials (Q : Matrix κ κ ℚ) (hQ : Commute Q Q.transpose)
    (r : κ → κ) (hr : Function.Involutive r)
    (hR : reversal r*Q.transpose=Q*reversal r)
    (N : Fin 4 → Fin 4 → Matrix κ κ ℚ) (signs : ∀ i j, IsSignMatrix (N i j))
    (gram : ∀ k l, ∑ j, N k j*(N l j).transpose =
      if k=l then (4*(Fintype.card κ:ℚ)) • 1 else 0)
    (polys : ∀ i j, ∃ p : Polynomial ℚ, N i j=aeval Q p) : Blocks κ := by
  refine ⟨N,r,hr,signs,gram,?_,?_,?_⟩
  · intro i j k l
    obtain ⟨p,hp⟩ := polys i j
    obtain ⟨q,hq⟩ := polys k l
    rw [hp,hq]
    exact ((Commute.all p q).map (aeval Q : Polynomial ℚ →ₐ[ℚ] Matrix κ κ ℚ)).eq
  · intro i j k l
    obtain ⟨p,hp⟩ := polys i j
    obtain ⟨q,hq⟩ := polys k l
    rw [hp,hq,transpose_eval]
    have h : Commute Q (aeval Q.transpose p) := semiconj_eval Q Q.transpose Q.transpose hQ p
    exact semiconj_eval (aeval Q.transpose p) Q Q h.symm q
  · intro i j
    obtain ⟨p,hp⟩ := polys i j
    rw [hp, transpose_eval]
    exact semiconj_eval (reversal r) Q.transpose Q hR p

end ButsonTowers.PeriodicBlockSubstitution
