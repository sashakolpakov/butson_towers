import ButsonTowers.DensityZeroClosure
import ButsonTowers.PrimeFamilyThin
import ButsonTowers.ThinSourceSets
import ButsonTowers.GeometricSourcesThin

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Both classical Paley orders at odd prime powers, before normalization. -/
def paleyOrders : Set ℕ := {n | ∃ q : ℕ, IsPrimePow q ∧
  (q%4=3 ∧ n=q+1 ∨ q%4=1 ∧ n=2*(q+1))}

theorem paleyOrders_thin (one : ProgressionPNT 1) (three : ProgressionPNT 3) : ThinSources paleyOrders := by
  apply ((firstFamily_thin one (t:=1) (by decide)).union (secondFamily_thin three (t:=1) (by decide))).mono
  rintro n ⟨q,hq,h⟩
  obtain ⟨p,e,hp,he,rfl⟩ := (isPrimePow_nat_iff _).mp hq
  obtain ⟨hm,rfl⟩|⟨hm,rfl⟩ := h
  · exact Or.inr ⟨p,e,hp,he,hm,by simp⟩
  · exact Or.inl ⟨p,e,0,hp,he,hm,by simp⟩

/-- All fixed sources, with the optional additions expressed as ordinary
orders before division by four. -/
def manuscriptSources (extra : Finset ℕ) (geometric : Finset (ℕ×ℕ)) : Set ℕ :=
  normalizedSources ((firstFamily 1∪firstFamily 631∪secondFamily 631∪paleyOrders)∪
    (extra:Set ℕ)∪⋃g∈geometric, {n | ∃r:ℕ, n=g.1*g.2^r})

theorem manuscriptSources_thin (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (extra : Finset ℕ) (geometric : Finset (ℕ×ℕ))
    (params : ∀g∈geometric,0<g.1 ∧ 2≤g.2) : ThinSources (manuscriptSources extra geometric) := by
  have h := ((firstFamily_thin one (t:=1) (by decide)).union
    (firstFamily_thin one (t:=631) (by decide))).union (secondFamily_thin three (t:=631) (by decide))
  apply ThinSources.normalized
  apply ((h.union (paleyOrders_thin one three)).union (thin_finite (Finset.finite_toSet extra))).union
  exact thin_finset_union geometric _ (fun g hg => thin_geometric g.1 g.2 (params g hg).1 (params g hg).2)

theorem manuscriptSources_include_one (extra : Finset ℕ) (geometric : Finset (ℕ×ℕ)) :
    1∈manuscriptSources extra geometric := by
  refine ⟨by decide,Or.inl (Or.inl (Or.inr ?_))⟩
  exact ⟨3,Nat.prime_three.isPrimePow,Or.inl ⟨rfl,rfl⟩⟩

/-- The density conclusion with all named seed families included. -/
theorem manuscriptClosure_density_zero (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (extra : Finset ℕ) (geometric : Finset (ℕ×ℕ))
    (params : ∀g∈geometric,0<g.1 ∧ 2≤g.2) {c : ℝ} (hc : 1<c) :
    LinearSparse (sourceClosure (manuscriptSources extra geometric)) c ∧
    Tendsto (fun x : ℝ => ((closedOrders (sourceClosure (manuscriptSources extra geometric)) c x).ncard:ℝ)/
      (closedOrders admissibleMultiples c x).ncard) atTop (𝓝 0) := by
  have thin := manuscriptSources_thin one three extra geometric params
  have pos : ∀a∈manuscriptSources extra geometric,0<a := fun _ h => h.1
  exact ⟨sourceClosure_density_zero _ pos thin hc,sourceClosure_admissible_proportion _ pos thin hc⟩

end ButsonTowers.MultiplicativeOrders
