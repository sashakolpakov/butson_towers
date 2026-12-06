import ButsonTowers.DesignSpence
import ButsonTowers.OneDesignProducts

namespace ButsonTowers.MultiplicativeOrders
open scoped BigOperators

/-- One independent prime power and recurrence stage in Theorem 1.1. -/
structure SpenceChoice where
  q : ℕ
  stage : ℕ
  primePower : IsPrimePow q
  residue : q%4=1

namespace SpenceChoice

def factor (c : SpenceChoice) := (c.q+1)*c.q^c.stage
def width (c : SpenceChoice) := ((c.q+1)/2)*c.q^c.stage

theorem twice_width (c : SpenceChoice) : 2*c.width=c.factor := by
  have hm := c.residue
  have even : 2*((c.q+1)/2)=c.q+1 := by omega
  unfold width factor
  rw [← mul_assoc,even]

theorem width_pos (c : SpenceChoice) : 0<c.width := by
  have hm := c.residue
  have hq : 0<c.q := by omega
  have half : 0<(c.q+1)/2 := by omega
  exact Nat.mul_pos half (pow_pos hq _)

/-- The singleton periodic T source gives the ordinary companion matrix at
every Spence width, using the same uniform field theorem as the fixed design. -/
theorem bare (c : SpenceChoice) : HadamardExists (4*c.width) := by
  let b (i : Fin 4) (_ : ZMod 1) : ℚ := if i=0 then 1 else 0
  have corr (s : ZMod 1) : (∑ i, ∑ x, b i x*b i (x+s))=if s=0 then (1:ℚ) else 0 := by
    have hs : s=0 := Subsingleton.elim _ _
    simp [b,hs,Fin.sum_univ_four]
  have onehot (x : ZMod 1) : ∃ k, (b k x=1 ∨ b k x= -1) ∧ ∀ j, j≠k → b j x=0 :=
    ⟨0, Or.inl (by simp [b]), fun j h => by simp [b,h]⟩
  have h := prime_power_spence_from_t b corr onehot c.primePower c.residue c.stage
  change HadamardExists (2*1*(c.q+1)*c.q^c.stage) at h
  rw [show 4*c.width=2*c.factor by rw [← c.twice_width]; ring]
  simpa [factor,mul_assoc] using h

end SpenceChoice

private theorem bare_inputs (l : List SpenceChoice) : ValidInputs (l.map SpenceChoice.width) := by
  intro n h
  obtain ⟨c,_,rfl⟩ := List.mem_map.mp h
  exact ⟨c.width_pos,c.bare⟩

/-- The first product order for arbitrary independent choices, from the
design at the head only. This order needs no twelve-input rule. -/
theorem spence_list_order {t : ℕ} (ht : 0<t) (c : SpenceChoice) (rest : List SpenceChoice)
    (hhead : HadamardExists (2*t*c.factor)) :
    HadamardExists (2*t*((c::rest).map SpenceChoice.factor).prod) := by
  have head : HadamardExists (4*(t*c.width)) := by
    rw [show 4*(t*c.width)=2*t*c.factor by rw [← c.twice_width]; ring]
    exact hhead
  have h := one_design_binary (rest.map SpenceChoice.width) ht c.width_pos head (bare_inputs rest)
  have he (x : SpenceChoice) : 2*(SpenceChoice.width x) = SpenceChoice.factor x := x.twice_width
  simpa [List.map_map,Function.comp_def,he] using h

theorem spence_list_optimal (twelve : MatrixProductRule 12 7) {t : ℕ} (ht : 0<t)
    (c : SpenceChoice) (rest : List SpenceChoice) (hhead : HadamardExists (2*t*c.factor)) :
    HadamardExists (4*2^((7*rest.length+10)/11)*t*((c::rest).map SpenceChoice.width).prod) := by
  have head : HadamardExists (4*(t*c.width)) := by
    rw [show 4*(t*c.width)=2*t*c.factor by rw [← c.twice_width]; ring]
    exact hhead
  simpa using one_design_optimal twelve (rest.map SpenceChoice.width) ht c.width_pos head (bare_inputs rest)

/-- Clearing the denominator in the manuscript's optimized order formula
keeps its meaning for every list length, including negative unnormalized
exponents of two. -/
theorem optimized_order_identity (t : ℕ) (c : SpenceChoice) (rest : List SpenceChoice) :
    (4*2^((7*rest.length+10)/11)*t*((c::rest).map SpenceChoice.width).prod) *
      2^(c::rest).length =
    (4*2^((7*rest.length+10)/11)*t)*((c::rest).map SpenceChoice.factor).prod := by
  have prod (l : List SpenceChoice) :
      (l.map SpenceChoice.factor).prod = 2^l.length*(l.map SpenceChoice.width).prod := by
    induction l with
    | nil => simp
    | cons a l ih =>
      simp only [List.map_cons,List.prod_cons,List.length_cons,pow_succ,ih]
      rw [← a.twice_width]
      ring
  rw [prod]
  ring

theorem spence_design_list {ι : Type} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    {t : ℕ} (ht : 0<t) (X : Fin 4 → Matrix ι ι ℚ)
    (norm : ∀ i, X i*(X i).transpose=(t:ℚ) • 1)
    (cross : ∀ i j, i≠j → X i*(X j).transpose+X j*(X i).transpose=0)
    (part : SignedPartition X) (card : Fintype.card ι=4*t)
    (c : SpenceChoice) (rest : List SpenceChoice) :
    HadamardExists (2*t*((c::rest).map SpenceChoice.factor).prod) ∧
    ∀ _ : MatrixProductRule 12 7,
      HadamardExists (4*2^((7*rest.length+10)/11)*t*((c::rest).map SpenceChoice.width).prod) := by
  have h : HadamardExists (2*t*c.factor) := by
    simpa [SpenceChoice.factor,mul_assoc] using design_spence X norm cross part card c.primePower c.residue c.stage
  exact ⟨spence_list_order ht c rest h, fun twelve => spence_list_optimal twelve ht c rest h⟩

end ButsonTowers.MultiplicativeOrders
