import ButsonTowers.WilliamsonFamilyInputs
import ButsonTowers.WilliamsonSourceProduct

namespace ButsonTowers.MultiplicativeOrders
open WilliamsonProduct

/-- Each additional recurrence factor multiplies the existing width by
twice its own width and retains the four symmetric commuting matrices. -/
theorem append_spence_quads {n : ℕ} (A : Quad (Fin n)) (l : List SpenceChoice) :
    Nonempty (Quad (Fin (n*(l.map SpenceChoice.factor).prod))) := by
  induction l generalizing n with
  | nil => exact ⟨A.transport (finCongr (by simp))⟩
  | cons c l ih =>
    obtain ⟨B⟩ := c.quad
    have size : Fintype.card ((Fin 2 × Fin n) × Fin c.width)=n*c.factor := by
      simp only [Fintype.card_prod,Fintype.card_fin]
      rw [←c.twice_width]; ring
    let C := (combine A B).transport (Fintype.equivFinOfCardEq size)
    obtain ⟨D⟩ := ih C
    exact ⟨D.transport (finCongr (by simp [mul_assoc]))⟩

theorem structured_spence_list (c : SpenceChoice) (l : List SpenceChoice) :
    Nonempty (Quad (Fin (c.width*(l.map SpenceChoice.factor).prod))) :=
  c.quad.elim (fun A => append_spence_quads A l)

/-- Applying the fixed design once to the surviving quadruple realizes
the first order formula with its actual matrix and its four coefficients. -/
theorem structured_spence_design {ι : Type} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    {t : ℕ} (X : Fin 4 → Matrix ι ι ℚ)
    (hnorm : ∀ i, X i*(X i).transpose=(t:ℚ) • 1)
    (hcross : ∀ i j, i≠j → X i*(X j).transpose+X j*(X i).transpose=0)
    (hpart : SignedPartition X) (hwidth : Fintype.card ι=4*t)
    (c : SpenceChoice) (l : List SpenceChoice) :
    ∃ Q : Quad (Fin (c.width*(l.map SpenceChoice.factor).prod)),
      IsHadamard (tensorSubstitute X Q.val) ∧
      Fintype.card (ι × Fin (c.width*(l.map SpenceChoice.factor).prod))=
        2*t*(c.factor*(l.map SpenceChoice.factor).prod) := by
  have p : 0<(l.map SpenceChoice.factor).prod := by
    induction l with
    | nil => simp
    | cons d l ih =>
      simp only [List.map_cons,List.prod_cons]
      have h : 0<d.factor := by rw [←d.twice_width]; exact Nat.mul_pos (by decide) d.width_pos
      exact Nat.mul_pos h ih
  obtain ⟨Q⟩ := structured_spence_list c l
  letI : NeZero (c.width*(l.map SpenceChoice.factor).prod) := ⟨(Nat.mul_pos c.width_pos p).ne'⟩
  refine ⟨Q,?_,?_⟩
  · apply tensor_substitute_hadamard X Q.val t _ hnorm hcross hpart Q.amicable
    rw [Fintype.card_prod,hwidth]
    push_cast
    ring
  · rw [Fintype.card_prod,Fintype.card_fin,hwidth,←c.twice_width]
    ring

end ButsonTowers.MultiplicativeOrders
