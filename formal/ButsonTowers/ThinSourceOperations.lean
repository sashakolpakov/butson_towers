import ButsonTowers.FixedProductsCounting

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

private theorem sourceSlice_mono {A B : Set ℕ} (h : A⊆B) {x:ℝ} (hx : 0≤x) :
    sourceSlice A x ⊆ sourceSlice B x := by
  intro n hn
  obtain ⟨ha,hx'⟩ := (mem_sourceSlice hx).mp hn
  exact (mem_sourceSlice hx).mpr ⟨h ha,hx'⟩

theorem ThinSources.mono {A B : Set ℕ} (h : ThinSources B) (inc : A⊆B) : ThinSources A := by
  obtain ⟨C,hC,bound⟩ := h
  refine ⟨C,hC,fun x hx => ?_⟩
  exact le_trans (by exact_mod_cast Finset.card_le_card (sourceSlice_mono inc (by linarith : 0≤x))) (bound x hx)

theorem ThinSources.union {A B : Set ℕ} (hA : ThinSources A) (hB : ThinSources B) : ThinSources (A∪B) := by
  classical
  obtain ⟨C,hC,ac⟩ := hA
  obtain ⟨D,hD,bd⟩ := hB
  refine ⟨C+D,add_pos hC hD,fun x hx => ?_⟩
  have x0 : 0≤x := by linarith
  have eqn : sourceSlice (A∪B) x=sourceSlice A x∪sourceSlice B x := by
    ext n
    simp only [Finset.mem_union,mem_sourceSlice x0,Set.mem_union]; tauto
  have card := Finset.card_union_le (sourceSlice A x) (sourceSlice B x)
  rw [eqn,add_mul,add_div]
  exact le_trans (by exact_mod_cast card) (add_le_add (ac x hx) (bd x hx))

theorem thinSources_of_eventual (A : Set ℕ) {C : ℝ} (hC : 0<C)
    (h : ∀ᶠ x : ℝ in atTop, ((sourceSlice A x).card:ℝ)≤C*x/Real.log x) : ThinSources A := by
  classical
  obtain ⟨M,hM⟩ := eventually_atTop.mp h
  let L := max 2 M
  let K := max (2*C) (2*Real.log (2*L))
  have hK : 0<K := (by positivity : 0<2*C).trans_le (le_max_left _ _)
  refine ⟨K,hK,fun x hx => ?_⟩
  have xp : 0<x := by linarith
  have lp : 0<Real.log (2*x) := Real.log_pos (by linarith)
  apply (le_div_iff₀ lp).mpr
  by_cases big : L≤x
  · have two : 2≤x := (le_max_left _ _).trans big
    have lx : 0<Real.log x := Real.log_pos (by linarith)
    have a := (le_div_iff₀ lx).mp (hM x ((le_max_right _ _).trans big))
    have ls : Real.log (2*x)≤2*Real.log x := by
      rw [Real.log_mul (by norm_num) xp.ne']; linarith [Real.log_le_log (by norm_num : (0:ℝ)<2) two]
    have k := mul_le_mul_of_nonneg_right (le_max_left (2*C) (2*Real.log (2*L))) xp.le
    have z := mul_le_mul_of_nonneg_left ls (Nat.cast_nonneg (α:=ℝ) (sourceSlice A x).card)
    dsimp only [K]; nlinarith
  · have count : ((sourceSlice A x).card:ℝ)≤2*x := by
      have card : (sourceSlice A x).card≤⌊x⌋₊+1 := by exact (Finset.card_filter_le ..).trans_eq (Finset.card_range _)
      have nr : ((sourceSlice A x).card:ℝ)≤⌊x⌋₊+1 := by exact_mod_cast card
      linarith [Nat.floor_le xp.le]
    have logle := Real.log_le_log (mul_pos (by norm_num : (0:ℝ)<2) xp) (show 2*x≤2*L by linarith)
    have k := mul_le_mul_of_nonneg_right (le_max_right (2*C) (2*Real.log (2*L))) xp.le
    exact (mul_le_mul_of_nonneg_right count lp.le).trans ((mul_le_mul_of_nonneg_left logle (by linarith : 0≤2*x)).trans (by dsimp only [K]; linarith))

end ButsonTowers.MultiplicativeOrders
