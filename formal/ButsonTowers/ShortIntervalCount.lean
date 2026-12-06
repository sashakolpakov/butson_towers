import ButsonTowers.ShortIntervalOrders
import ButsonTowers.ShortIntervalLogGrowth

/-! A single width bound at x supplies the dyadic grid orders through min(c,2)x. -/

namespace ButsonTowers.ShortIntervalBound
open Filter ShortIntervals
open scoped Topology

/-- The number of distinct real Hadamard orders in the closed interval [x,y]. -/
noncomputable def intervalCount (x y : ℝ) : ℕ := by
  classical
  exact ((Finset.range (⌊y⌋₊+1)).filter (fun n : ℕ => x ≤ (n:ℝ) ∧ HadamardExists n)).card

private theorem grid_lower {x δ : ℝ} {E : ℕ} (hx : 0≤x) (hd : 0<δ) (hd1 : δ≤1)
    (he : 1≤E) (room : 2*2^E ≤ δ*x)
    (width : OddWidthThrough (⌊x⌋₊+1) E) :
    δ*x/(2*2^E) ≤ (intervalCount x ((1+δ)*x):ℝ) := by
  classical
  let D : ℝ := 2^E
  have dp : 0<D := by dsimp [D]; positivity
  have d2 : 2≤D := by
    calc (2:ℝ) = 2^1 := by norm_num
         _ ≤ 2^E := pow_le_pow_right₀ (by norm_num) he
  let len := ⌊δ*x/D⌋₊
  let q := ⌊x/D⌋₊
  let g := fun j : ℕ => 2^E*(q+(j+1))
  have inj : Function.Injective g := by
    intro j k h
    have h' := Nat.eq_of_mul_eq_mul_left (Nat.two_pow_pos E) h
    omega
  let target := (Finset.range (⌊(1+δ)*x⌋₊+1)).filter (fun n : ℕ => x≤(n:ℝ) ∧ HadamardExists n)
  have sub : (Finset.range len).image g ⊆ target := by
    intro n hn
    obtain ⟨j,hj,rfl⟩ := Finset.mem_image.mp hn
    have hj' := Finset.mem_range.mp hj
    let k := q+(j+1)
    have hg : (g j:ℝ)=D*(k:ℝ) := by simp [g,D,k]
    have qlo := Nat.lt_floor_add_one (x/D)
    have qhi : (q:ℝ)≤x/D := Nat.floor_le (div_nonneg hx dp.le)
    have lhi : (len:ℝ)≤δ*x/D := Nat.floor_le (by positivity)
    have kmin : (q:ℝ)+1≤k := by dsimp [k]; push_cast; linarith [Nat.cast_nonneg (α:=ℝ) j]
    have kmax : (k:ℝ)≤(q:ℝ)+len := by exact_mod_cast Nat.add_le_add_left hj' q
    have lo : x < (g j:ℝ) := by
      rw [hg,mul_comm]
      exact (div_lt_iff₀ dp).mp (qlo.trans_le kmin)
    have hi : (g j:ℝ) ≤ (1+δ)*x := by
      rw [hg,mul_comm]
      apply (le_div_iff₀ dp).mp
      calc
        (k:ℝ) ≤ (q:ℝ)+len := kmax
        _ ≤ x/D+δ*x/D := add_le_add qhi lhi
        _ = (1+δ)*x/D := by ring
    have kp : 0<k := by dsimp [k]; omega
    have kle : (k:ℝ) ≤ x := by
      have h2 := mul_le_mul_of_nonneg_right d2 (by positivity : 0≤(k:ℝ))
      have hδ := mul_le_mul_of_nonneg_right hd1 hx
      rw [hg] at hi
      nlinarith
    have kbound := (Nat.le_floor kle).trans (Nat.le_succ _)
    exact Finset.mem_filter.mpr ⟨Finset.mem_range.mpr (Nat.lt_succ_of_le (Nat.le_floor hi)),
      lo.le,whole_grid width kp kbound⟩
  have hlen : len ≤ intervalCount x ((1+δ)*x) := by
    simpa [intervalCount,target,Finset.card_image_of_injective _ inj] using
      Finset.card_le_card sub
  have lmin := Nat.lt_floor_add_one (δ*x/D)
  have amin : 2 ≤ δ*x/D := (le_div_iff₀ dp).mpr room
  have : δ*x/D/2 ≤ (len:ℝ) := by dsimp [len]; linarith
  calc δ*x/(2*2^E) = δ*x/D/2 := by dsimp [D]; ring
       _ ≤ (len:ℝ) := this
       _ ≤ _ := by exact_mod_cast hlen

private theorem count_mono (x : ℝ) {y z : ℝ} (h : y≤z) :
    intervalCount x y ≤ intervalCount x z := by
  classical
  apply Finset.card_le_card
  intro n hn
  obtain ⟨r,prop⟩ := Finset.mem_filter.mp hn
  exact Finset.mem_filter.mpr ⟨Finset.mem_range.mpr ((Finset.mem_range.mp r).trans_le
    (Nat.succ_le_succ (Nat.floor_mono h))),prop⟩

theorem UniformDyadicOrders.fixedRatio (h : UniformDyadicOrders) :
    ∃ C₂ : ℕ, ∀ c : ℝ, 1<c → ∀ᶠ x : ℝ in atTop,
        x/2^(C₂*3^logStar x) ≤ (intervalCount x (c*x):ℝ) := by
  obtain ⟨C,hC⟩ := h
  refine ⟨C+2,?_⟩
  intro c hc
  let δ := min (c-1) 1
  have hd : 0<δ := lt_min (by linarith) (by norm_num)
  have hδ := min_le_left (c-1) (1:ℝ)
  have h1 : δ≤1 := min_le_right _ _
  obtain ⟨K,hK⟩ := exists_nat_gt (2/δ)
  filter_upwards [eventually_gap_sq_le (C+1),logStar_tendsto.eventually (eventually_ge_atTop K),
    eventually_ge_atTop (0:ℝ)] with x hsmall hlevel hx
  let G := 3^logStar x
  let E := (C+1)*G
  have Gpos : 0<G := by dsimp [G]; positivity
  have LE : G≤E := by dsimp [E]; nlinarith
  have Epos : 1≤E := by omega
  have boundK : (K:ℝ) ≤ 2^G := by
    have toG : logStar x ≤ G := (Nat.lt_two_pow_self (n:=logStar x)).le.trans
      (Nat.pow_le_pow_left (by decide : (2:ℕ)≤3) _)
    exact_mod_cast (hlevel.trans (toG.trans (Nat.lt_two_pow_self (n:=G)).le))
  have gap_pos : (0:ℝ)<2^E := by positivity
  have absorb : 2 ≤ δ*(2:ℝ)^G := by
    have large := (div_lt_iff₀ hd).mp (hK.trans_le boundK)
    linarith
  have lg : (2:ℝ)^G ≤ 2^E := pow_le_pow_right₀ (by norm_num) LE
  have largeD : 2 ≤ δ*(2:ℝ)^E := absorb.trans (mul_le_mul_of_nonneg_left lg hd.le)
  have room : 2*(2:ℝ)^E ≤ δ*x := by
    change ((2:ℝ)^E)^2 ≤ x at hsmall
    calc 2*(2:ℝ)^E ≤ (δ*(2:ℝ)^E)*2^E := mul_le_mul_of_nonneg_right largeD gap_pos.le
         _ = δ*((2:ℝ)^E)^2 := by ring
         _ ≤ δ*x := mul_le_mul_of_nonneg_left hsmall hd.le
  have width : OddWidthThrough (⌊x⌋₊+1) E := by
    intro q hq odd
    obtain ⟨e,he,mat⟩ := hC x hx q hq odd
    refine ⟨e,he.trans ?_,mat⟩
    change C*G ≤ (C+1)*G
    exact Nat.mul_le_mul_right G (by omega)
  have den : (2:ℝ)^((C+2)*G) = 2^E*2^G := by
    rw [←pow_add]
    congr 1
    dsimp [E]
    ring
  change x/(2:ℝ)^((C+2)*G) ≤ _
  calc
    x/(2:ℝ)^((C+2)*G) ≤ δ*x/(2*2^E) := by
      rw [den,div_le_div_iff₀ (by positivity) (by positivity)]
      have := mul_le_mul_of_nonneg_left absorb (mul_nonneg hx gap_pos.le)
      nlinarith only [this]
    _ ≤ (intervalCount x ((1+δ)*x):ℝ) := grid_lower hx hd h1 Epos room width
    _ ≤ _ := by
      exact_mod_cast count_mono x (mul_le_mul_of_nonneg_right
        (show 1+δ≤c by change 1+min (c-1) 1≤c; linarith) hx)

/-- The constant in the exponent is independent of the fixed interval ratio. -/
theorem hadamard_orders_in_fixed_ratio_intervals {κ n₀ : ℕ}
    (smooth : ShortIntervalLengths.ThreeLogSmooth κ n₀) :
    ∃ C₂ : ℕ, ∀ c : ℝ, 1<c → ∀ᶠ x : ℝ in atTop,
      x/2^(C₂*3^logStar x) ≤ (intervalCount x (c*x):ℝ) :=
  (uniform_dyadic_orders_of_three_smooth_summands smooth).fixedRatio

end ButsonTowers.ShortIntervalBound
