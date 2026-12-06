import ButsonTowers.ThinSourceOperations
import ButsonTowers.ResiduePrimeBins

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Cumulative thinness follows by counting the affine prime core and
bounding every exceptional prime power below the same upper cutoff. -/
private theorem thin_core_and_exceptions (S : Set ℕ) {m a : ℕ} (hm : 0<m)
    (pnt : ProgressionPNT a)
    (err : ∀ X : ℕ, {n | n∈S ∧ n∉primeOutput m a ∧ n≤X}.ncard ≤
      2*((X.sqrt+1)*(Nat.log 2 X+1))) : ThinSources S := by
  classical
  apply thinSources_of_eventual S (C:=2) (by norm_num)
  have hp := pnt.eventually (eventually_lt_nhds (by norm_num : (1/2:ℝ)<1))
  have he := (negligible_exceptions (c:=2) (by norm_num)).eventually (eventually_lt_nhds zero_lt_one)
  filter_upwards [hp,he,eventually_gt_atTop (1:ℝ)] with x primeB extraB hx
  let X := ⌈2*x⌉₊
  let P := {p : ℕ | p∈residuePrimes a ∧ (p:ℝ)≤x}
  let E := {n : ℕ | n∈S ∧ n∉primeOutput m a ∧ n≤X}
  let f (p : ℕ) := m*(p+1)
  have pfin : P.Finite := (Set.finite_le_nat ⌊x⌋₊).subset (fun _ z => Nat.le_floor z.2)
  have efin : E.Finite := (Set.finite_le_nat X).subset (fun _ z => z.2.2)
  have sub : (sourceSlice S x:Set ℕ)⊆f '' P∪E := by
    intro n hn
    obtain ⟨hS,hnx⟩ := (mem_sourceSlice (by linarith : 0≤x)).mp hn
    by_cases core : n∈primeOutput m a
    · obtain ⟨p,prime,res,rfl⟩ := core
      have pp : p≤m*(p+1) := by nlinarith [Nat.mul_le_mul_right (p+1) (show 1≤m by omega)]
      exact Or.inl ⟨p,⟨⟨prime,res⟩,(by exact_mod_cast pp : (p:ℝ)≤(m*(p+1):ℕ)).trans hnx⟩,rfl⟩
    · right
      exact ⟨hS,core,by exact_mod_cast (show (n:ℝ)≤(X:ℝ) from hnx.trans ((by linarith : x≤2*x).trans (Nat.le_ceil _)))⟩
  have bound := (Set.ncard_le_ncard sub ((pfin.image f).union efin)).trans (Set.ncard_union_le _ _)
  rw [Set.ncard_coe_finset] at bound
  have upper := bound.trans (Nat.add_le_add (Set.ncard_image_le pfin) (err X))
  have cast : ((sourceSlice S x).card:ℝ)≤progressionCount a x+exceptionBound X := by
    have raw : ((sourceSlice S x).card:ℝ)≤(P.ncard:ℝ)+2*(((X.sqrt:ℝ)+1)*((Nat.log 2 X:ℝ)+1)) := by
      exact_mod_cast upper
    change _≤(P.ncard:ℝ)+_
    dsimp only [exceptionBound]
    linarith
  have d : 0<x/Real.log x := div_pos (by linarith) (Real.log_pos hx)
  change progressionCount a x/(x/Real.log x)<1 at primeB
  change exceptionBound X/(x/Real.log x)<1 at extraB
  have h₁ := (div_lt_iff₀ d).mp primeB
  have h₂ := (div_lt_iff₀ d).mp extraB
  linarith only [cast,h₁,h₂,show 2*x/Real.log x=2*(x/Real.log x) by ring]

theorem firstFamily_thin (pnt : ProgressionPNT 1) {t : ℕ} (ht : 0<t) : ThinSources (firstFamily t) :=
  thin_core_and_exceptions _ (m:=2*t) (by positivity) pnt (fun X => firstFamily_error_bound t X ht)

theorem secondFamily_thin (pnt : ProgressionPNT 3) {t : ℕ} (ht : 0<t) : ThinSources (secondFamily t) :=
  thin_core_and_exceptions _ ht pnt (fun X => secondFamily_error_bound t X ht)

end ButsonTowers.MultiplicativeOrders
