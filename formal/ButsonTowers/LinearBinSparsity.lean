import ButsonTowers.DyadicPrimeLayers

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Closed-interval density normalized by the left endpoint. -/
noncomputable def linearBin (S : Set ℕ) (c x : ℝ) : ℝ :=
  (closedOrders S c x).ncard/x

def LinearSparse (S : Set ℕ) (c : ℝ) : Prop := Tendsto (linearBin S c) atTop (𝓝 0)

private theorem bin_nonneg (S : Set ℕ) (c : ℝ) {x : ℝ} (hx : 0≤x) : 0≤linearBin S c x :=
  div_nonneg (Nat.cast_nonneg _) hx

theorem linearBin_cover {S T U : Set ℕ} {c x : ℝ} (hx : 0≤x)
    (inc : closedOrders S c x ⊆ closedOrders T c x ∪ closedOrders U c x) :
    linearBin S c x≤linearBin T c x+linearBin U c x := by
  rw [linearBin,linearBin,linearBin,←add_div]
  apply div_le_div_of_nonneg_right _ hx
  exact_mod_cast (Set.ncard_le_ncard inc ((closedOrders_finite T c x).union
    (closedOrders_finite U c x))).trans (Set.ncard_union_le _ _)

theorem LinearSparse.union {S T : Set ℕ} {c : ℝ} (hS : LinearSparse S c) (hT : LinearSparse T c) :
    LinearSparse (S∪T) c := by
  apply squeeze_zero'
  · filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx using bin_nonneg _ _ hx
  · filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx
    apply linearBin_cover hx
    rintro n ⟨h,l,r⟩
    exact h.elim (fun hn => Or.inl ⟨hn,l,r⟩) (fun hn => Or.inr ⟨hn,l,r⟩)
  · simpa using hS.add hT

theorem linearSparse_range_union (K : ℕ) (S : ℕ → Set ℕ) {c : ℝ}
    (h : ∀ i, LinearSparse (S i) c) : LinearSparse (⋃ i∈Finset.range K,S i) c := by
  classical
  generalize Finset.range K = s
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.notMem_empty,Set.iUnion_of_empty,Set.iUnion_empty]
    have eqn : linearBin ∅ c = fun _ => 0 := by
      ext x
      simp [linearBin,closedOrders]
    rw [LinearSparse,eqn]
    exact tendsto_const_nhds
  | insert i s _ ih => simpa using (h i).union ih

theorem LinearSparse.dyadic {S : Set ℕ} {c : ℝ} (h : LinearSparse S c) (d : ℕ) :
    LinearSparse ((fun n : ℕ => 2^d*n) '' S) c := by
  let a : ℝ := 2^d
  have ha : 0<a := by dsimp [a]; positivity
  have hv := (show Tendsto (linearBin S c) atTop (𝓝 0) from h).comp
    (show Tendsto (fun x:ℝ => x/a) atTop atTop from tendsto_id.atTop_div_const ha)
  have he : linearBin ((fun n : ℕ => 2^d*n) '' S) c = fun x => linearBin S c (x/a)/a := by
    ext x
    simp only [linearBin,scaled_bin,a]
    field_simp
  rw [LinearSparse,he]
  simpa using hv.div_const a

theorem linearBin_positive_multiples_bound (J : ℕ) {c x : ℝ} (hc : 0≤c) (hx : 0<x) :
    linearBin ((fun n : ℕ => 2^J*n) '' Set.Ioi 0) c x ≤ c/2^J := by
  rw [linearBin,scaled_bin]
  let y : ℝ := x/2^J
  have hy : 0≤y := by dsimp [y]; positivity
  have sub : closedOrders (Set.Ioi 0) c y ⊆ Set.Ioc 0 ⌊c*y⌋₊ :=
    fun _ z => ⟨z.1,Nat.le_floor z.2.2⟩
  have h := Set.ncard_le_ncard sub (Set.finite_Ioc _ _)
  rw [Set.ncard_Ioc_nat,Nat.sub_zero] at h
  have hb := (show ((closedOrders (Set.Ioi 0) c y).ncard:ℝ)≤⌊c*y⌋₊ by
    exact_mod_cast h).trans (Nat.floor_le (mul_nonneg hc hy))
  exact (div_le_iff₀ hx).mpr (by convert hb using 1; dsimp [y]; ring)

end ButsonTowers.MultiplicativeOrders
