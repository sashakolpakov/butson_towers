import ButsonTowers.CombinedPrimeFamilies
import ButsonTowers.FirstFamilyDoublings
import ButsonTowers.AlmostDisjointLayers

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

def combinedDoublings (t : ℕ) : Set ℕ := ⋃ d : ℕ, combinedFamily (2^d*t)

theorem combinedFamily_layer (d t : ℕ) :
    combinedFamily (2^d*t)=(fun n : ℕ => 2^d*n) '' combinedFamily t := by
  have g : secondFamily (2^d*t)=(fun n : ℕ => 2^d*n) '' secondFamily t := by
    ext n
    constructor
    · rintro ⟨p,j,hp,hj,hm,rfl⟩
      exact ⟨_,⟨p,j,hp,hj,hm,rfl⟩,by ring⟩
    · rintro ⟨_,⟨p,j,hp,hj,hm,rfl⟩,rfl⟩
      exact ⟨p,j,hp,hj,hm,by ring⟩
  rw [combinedFamily,combinedFamily,firstFamily_layer,g,Set.image_union]

private theorem positive_combined {t n : ℕ} (ht : 0<t) (hn : n∈combinedFamily t) : 0<n := by
  rcases hn with ⟨p,e,r,hp,_,_,rfl⟩|⟨p,e,_,_,_,rfl⟩
  · exact Nat.mul_pos (Nat.mul_pos (by omega) (Nat.succ_pos _)) (pow_pos (pow_pos hp.pos _) _)
  · exact Nat.mul_pos ht (Nat.succ_pos _)

private theorem trivial_combined {t : ℕ} (ht : 0<t) {c x : ℝ} (hc : 0<c) (hx : 0<x) :
    ((closedOrders (combinedFamily t) c x).ncard:ℝ) ≤ c*x := by
  have incl : closedOrders (combinedFamily t) c x ⊆ Set.Ioc 0 ⌊c*x⌋₊ :=
    fun _ h => ⟨positive_combined ht h.1,Nat.le_floor h.2.2⟩
  have h := Set.ncard_le_ncard incl (Set.finite_Ioc _ _)
  rw [Set.ncard_Ioc_nat,Nat.sub_zero] at h
  exact (show ((closedOrders (combinedFamily t) c x).ncard:ℝ)≤⌊c*x⌋₊ by exact_mod_cast h).trans
    (Nat.floor_le (mul_nonneg hc.le hx.le))

theorem combined_doubling_orders {t : ℕ} (base : ∀ n ∈ combinedFamily t, HadamardExists n) :
    ∀ n ∈ combinedDoublings t, HadamardExists n := by
  intro n hn
  obtain ⟨d,hd⟩ := Set.mem_iUnion.mp hn
  rw [combinedFamily_layer] at hd
  obtain ⟨m,hm,rfl⟩ := hd
  exact ShortIntervals.dyadic_multiple (base m hm) d

/-- Distinct orders in the union of every Sylvester doubling of both
families. Equal output orders are assigned to their first doubling layer. -/
theorem combinedDoublings_asymptotic (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (sieve : LinearPairUpperSieve) {t : ℕ} (ht : 0<t) {c : ℝ} (hc : 1<c) :
    BinDensity (combinedDoublings t) c (3*(c-1)/(2*t)) := by
  let L (d : ℕ) := combinedFamily (2^d*t)
  let B (x : ℝ) : ℝ := (closedOrders (combinedFamily t) c x).ncard
  let a := 3*(c-1)/(4*t)
  have big : Tendsto (fun x => B x/(x/Real.log x)) atTop (𝓝 a) := combinedFamily_asymptotic one three sieve ht hc
  have pos (d : ℕ) : 0<2^d*t := Nat.mul_pos (by positivity) ht
  have layers (d : ℕ) : BinDensity (disjointed L d) c (a*(1/2:ℝ)^d) := by
    apply disjointed_bin_density
    · have h := combinedFamily_asymptotic one three sieve (pos d) hc
      change BinDensity (L d) c _ at h
      convert h using 1
      dsimp [a]; push_cast; rw [one_div_pow]; ring
    · intro j hj
      apply combinedFamily_overlap one three sieve (pos d) (pos j) _ hc
      have h : (2:ℕ)^j<2^d := Nat.pow_lt_pow_right (by decide) hj
      exact (Nat.mul_lt_mul_of_pos_right h ht).ne'
  obtain ⟨C,_,major⟩ := dyadic_bin_majorant B (by linarith : 0<c) (fun _ _ => Nat.cast_nonneg _)
    (fun _ hx => trivial_combined ht (by linarith) hx) big
  have sg : Summable (fun d : ℕ => (1/2:ℝ)^d) := summable_geometric_of_lt_one (by norm_num) (by norm_num)
  have sw : Summable (fun d : ℕ => (d:ℝ)*(1/2:ℝ)^d) := by
    simpa using summable_pow_mul_geometric_of_norm_lt_one (R:=ℝ) 1 (r:=1/2) (by norm_num)
  have sb : Summable (fun d : ℕ => C*((1+(d:ℝ))*(1/2:ℝ)^d)) := by
    simpa [add_mul] using (sg.add sw).mul_left C
  have hmaj : ∀ᶠ x : ℝ in atTop, ∀ d : ℕ, ‖binRatio (disjointed L d) c x‖≤C*((1+(d:ℝ))*(1/2:ℝ)^d) := by
    filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    intro d
    have h := major x hx d
    have he : B (x/2^d) = ((closedOrders (L d) c x).ncard:ℝ) := by
      dsimp [B,L]; rw [combinedFamily_layer,scaled_bin]
    rw [he] at h
    change ‖binRatio (L d) c x‖≤_ at h
    rw [Real.norm_eq_abs,abs_of_nonneg (binRatio_nonneg _ _ hx)] at h ⊢
    exact (binRatio_mono (disjointed_le L d) c hx).trans h
  have hlim := tendsto_tsum_of_dominated_convergence sb layers hmaj
  rw [tsum_mul_left,tsum_geometric_two] at hlim
  have eqn (x : ℝ) : binRatio (combinedDoublings t) c x=∑' d, binRatio (disjointed L d) c x := by
    let K := ⌊c*x⌋₊+1
    have empty (d : ℕ) (hd : K≤d) : closedOrders (L d) c x=∅ := by
      apply Set.eq_empty_iff_forall_notMem.mpr
      rintro n ⟨hn,_,hy⟩
      change n∈combinedFamily (2^d*t) at hn
      rw [combinedFamily_layer] at hn
      obtain ⟨m,hm,rfl⟩ := hn
      have hi := Nat.le_floor hy
      change 2^d*m≤⌊c*x⌋₊ at hi
      have hle := d.lt_two_pow_self.le
      have he : 2^d≤2^d*m := Nat.le_mul_of_pos_right _ (positive_combined ht hm)
      omega
    unfold binRatio
    rw [tsum_div_const,←partitioned_bin_count L c x K empty]
    rfl
  change Tendsto (fun x => binRatio (combinedDoublings t) c x) _ _
  simp only [eqn]
  convert hlim using 2
  dsimp [a]; ring

end ButsonTowers.MultiplicativeOrders
