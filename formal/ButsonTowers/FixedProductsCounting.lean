import ButsonTowers.BinDensityUnions

namespace ButsonTowers.MultiplicativeOrders

/-- The finite source parameters up to the real cutoff. -/
noncomputable def sourceSlice (A : Set ℕ) (x : ℝ) : Finset ℕ := by
  classical exact (Finset.range (⌊x⌋₊+1)).filter (·∈A)

theorem mem_sourceSlice {A : Set ℕ} {x : ℝ} (hx : 0≤x) {a : ℕ} :
    a∈sourceSlice A x ↔ a∈A ∧ (a:ℝ)≤x := by
  classical
  simp only [sourceSlice,Finset.mem_filter,Finset.mem_range,Nat.lt_succ_iff,Nat.le_floor_iff hx,and_comm]

/-- A global constant after increasing it to cover the bounded initial interval. -/
def ThinSources (A : Set ℕ) : Prop :=
  ∃ C : ℝ, 0<C ∧ ∀ x : ℝ, 1≤x → ((sourceSlice A x).card : ℝ)≤C*x/Real.log (2*x)

noncomputable def sourceReciprocal (A : Set ℕ) (x : ℝ) : ℝ :=
  ∑ a ∈ sourceSlice A x, ((a:ℝ)⁻¹)

/-- Ordered source lists, counting their products only once. -/
def fixedProducts (A : Set ℕ) (k : ℕ) : Set ℕ :=
  {n | ∃ l : List ℕ, l.length=k ∧ (∀ a∈l, a∈A) ∧ n=l.prod}

end ButsonTowers.MultiplicativeOrders
