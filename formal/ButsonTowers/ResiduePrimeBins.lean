import ButsonTowers.PrimeFamilyAsymptotics
import ButsonTowers.DyadicPrimeLayers

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

def residuePrimes (a : ℕ) : Set ℕ := {p | p.Prime ∧ p%4=a}
def primeOutput (m a : ℕ) : Set ℕ := {n | ∃ p, p.Prime ∧ p%4=a ∧ n=m*(p+1)}
def secondFamily (t : ℕ) : Set ℕ :=
  {n | ∃ p e : ℕ, p.Prime ∧ 0<e ∧ p^e%4=3 ∧ n=t*(p^e+1)}

noncomputable def progressionCount (a : ℕ) (x : ℝ) : ℝ :=
  ({p : ℕ | p ∈ residuePrimes a ∧ (p:ℝ)≤x}.ncard : ℝ)

def ProgressionPNT (a : ℕ) : Prop :=
  Tendsto (fun x : ℝ => progressionCount a x/(x/Real.log x)) atTop (𝓝 (1/2))

theorem oneFour_progression (h : PrimeNumberTheoremOneFour) : ProgressionPNT 1 := h

private theorem prime_bin (m a : ℕ) (hm : 0<m) (x y : ℝ) :
    (orderBin (primeOutput m a) x y).ncard =
    (orderBin (residuePrimes a) (x/m-1) (y/m-1)).ncard := by
  let f (p : ℕ) := m*(p+1)
  have hr : (0:ℝ)<m := by exact_mod_cast hm
  have he (p : ℕ) : (f p : ℝ) = ((p:ℝ)+1)*m := by simp [f]; ring
  have hset : orderBin (primeOutput m a) x y =
      f '' orderBin (residuePrimes a) (x/m-1) (y/m-1) := by
    ext n
    constructor
    · rintro ⟨⟨p, hp, hmod, rfl⟩, hx, hy⟩
      change x<(f p : ℝ) at hx
      change (f p : ℝ)≤y at hy
      rw [he] at hx hy
      exact ⟨p, ⟨⟨hp,hmod⟩, by linarith [(div_lt_iff₀ hr).mpr hx],
                             by linarith [(le_div_iff₀ hr).mpr hy]⟩, rfl⟩
    · rintro ⟨p, ⟨⟨hp,hmod⟩,hx,hy⟩, rfl⟩
      refine ⟨⟨p,hp,hmod,rfl⟩, ?_, ?_⟩ <;> rw [he]
      · exact (div_lt_iff₀ hr).mp (by linarith)
      · exact (le_div_iff₀ hr).mp (by linarith)
  rw [hset]
  apply Set.InjOn.ncard_image
  intro p _ q _ heq
  have := Nat.eq_of_mul_eq_mul_left hm heq
  omega

private theorem bin_difference (a : ℕ) {x y : ℝ} (hxy : x≤y) :
    ((orderBin (residuePrimes a) x y).ncard:ℝ)=progressionCount a y-progressionCount a x := by
  let π (z : ℝ) := {p : ℕ | p∈residuePrimes a ∧ (p:ℝ)≤z}
  have fin : (π y).Finite := (Set.finite_le_nat ⌊y⌋₊).subset fun _ hp => Nat.le_floor hp.2
  have hset : orderBin (residuePrimes a) x y = π y \ π x := by
    ext p
    constructor
    · rintro ⟨h,hx,hy⟩; exact ⟨⟨h,hy⟩,fun c => hx.not_ge c.2⟩
    · rintro ⟨⟨hp,hy⟩,hx⟩; exact ⟨hp,lt_of_not_ge (fun h => hx ⟨hp,h⟩),hy⟩
  have incl : π x ⊆ π y := fun _ h => ⟨h.1,h.2.trans hxy⟩
  rw [hset,eq_sub_iff_add_eq]
  change ((π y \ π x).ncard:ℝ) + ((π x).ncard:ℝ) = ((π y).ncard:ℝ)
  exact_mod_cast Set.ncard_sdiff_add_ncard_of_subset incl fin

theorem primeOutput_halfOpen_asymptotic {m a : ℕ} (hm : 0<m) (pnt : ProgressionPNT a)
    {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((orderBin (primeOutput m a) x (c*x)).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/(2*m))) := by
  have hr : (0:ℝ)<m := by exact_mod_cast hm
  have hi := affine_count_of_half_limit _ pnt (div_pos (show 0<c by linarith) hr)
  have lo := affine_count_of_half_limit _ pnt (one_div_pos.mpr hr)
  have he : (fun x : ℝ => ((orderBin (primeOutput m a) x (c*x)).ncard:ℝ)/(x/Real.log x)) =ᶠ[atTop]
      fun x => progressionCount a (c/m*x-1)/(x/Real.log x)-progressionCount a (1/m*x-1)/(x/Real.log x) := by
    filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
    rw [prime_bin m a hm,bin_difference a (by
      apply sub_le_sub_right; apply div_le_div_of_nonneg_right _ hr.le; nlinarith),sub_div]
    ring_nf
  apply (tendsto_congr' he).mpr
  have hcst : c/(m:ℝ)/2 - (1/m)/2 = (c-1)/(2*m) := by field_simp
  rw [←hcst]
  exact hi.sub lo

theorem primeOutput_subset_second (t : ℕ) : primeOutput t 3 ⊆ secondFamily t := by
  rintro n ⟨p,hp,hm,rfl⟩
  exact ⟨p,1,hp,by decide,by simpa using hm,by simp⟩

theorem secondFamily_error_bound (t X : ℕ) (ht : 0<t) :
    {n | n∈secondFamily t ∧ n∉primeOutput t 3 ∧ n≤X}.ncard ≤
      2*((Nat.sqrt X+1)*(Nat.log 2 X+1)) := by
  classical
  let grid := Finset.range (Nat.sqrt X+1) ×ˢ Finset.range (Nat.log 2 X+1)
  let f (z : ℕ×ℕ) := t*(z.1^z.2+1)
  have sub : {n | n∈secondFamily t ∧ n∉primeOutput t 3 ∧ n≤X} ⊆ (grid.image f : Finset ℕ) := by
    rintro n ⟨⟨p,e,hp,he,hm,rfl⟩,hn,hX⟩
    have e2 : 2≤e := by
      by_contra! h
      have e1 : e=1 := by omega
      exact hn ⟨p,hp,by simpa [e1] using hm,by simp [e1]⟩
    have qx : p^e≤X := by nlinarith [Nat.mul_le_mul_right (p^e+1) (show 1≤t by omega)]
    have ps := Nat.le_sqrt'.mpr ((Nat.pow_le_pow_right hp.pos e2).trans qx)
    have es := Nat.le_log_of_pow_le (by decide : 1<2) ((Nat.pow_le_pow_left hp.two_le e).trans qx)
    exact Finset.mem_image.mpr ⟨(p,e),by simp [grid,ps,es],rfl⟩
  calc
    _ ≤ ((grid.image f : Finset ℕ):Set ℕ).ncard := Set.ncard_le_ncard sub (Finset.finite_toSet _)
    _ ≤ grid.card := by rw [Set.ncard_coe_finset]; exact Finset.card_image_le
    _ ≤ _ := by simp [grid]

/-- Transfer the half-open prime-core limit to the closed interval while
counting possible lower endpoints and all exceptional orders. -/
theorem closed_bin_of_core (S A : Set ℕ) (inc : A⊆S)
    (err : ∀ X : ℕ, {n | n∈S ∧ n∉A ∧ n≤X}.ncard ≤ 2*((X.sqrt+1)*(Nat.log 2 X+1)))
    {c l : ℝ} (hc : 1<c)
    (lim : Tendsto (fun x : ℝ => ((orderBin A x (c*x)).ncard:ℝ)/(x/Real.log x)) atTop (𝓝 l)) :
    Tendsto (fun x : ℝ => ((closedOrders S c x).ncard:ℝ)/(x/Real.log x)) atTop (𝓝 l) := by
  have bounds (x : ℝ) :
      (orderBin A x (c*x)).ncard ≤ (closedOrders S c x).ncard ∧
      ((closedOrders S c x).ncard:ℝ) ≤ (orderBin A x (c*x)).ncard+exceptionBound ⌈c*x⌉₊ := by
    let X := ⌈c*x⌉₊
    let core := orderBin A x (c*x)
    let extra := {n : ℕ | n∈S ∧ n∉A ∧ n≤X}
    let edge := {n : ℕ | (n:ℝ)=x ∧ n≤X}
    have fsub : ∀ n ∈ closedOrders S c x, n≤X := fun _ h => Nat.cast_le.mp (h.2.2.trans (Nat.le_ceil _))
    have fcore : core.Finite := (Set.finite_le_nat X).subset fun _ z => Nat.cast_le.mp (z.2.2.trans (Nat.le_ceil _))
    have fext : extra.Finite := (Set.finite_le_nat X).subset fun _ z => z.2.2
    have fedge : edge.Finite := (Set.finite_le_nat X).subset fun _ z => z.2
    have sub : core ⊆ closedOrders S c x := fun _ z => ⟨inc z.1,z.2.1.le,z.2.2⟩
    have cover : closedOrders S c x ⊆ (core∪edge)∪extra := by
      intro n z
      by_cases hn : n∈A
      · rcases z.2.1.eq_or_lt with h|h
        · exact Or.inl (Or.inr ⟨h.symm,fsub n z⟩)
        · exact Or.inl (Or.inl ⟨hn,h,z.2.2⟩)
      · exact Or.inr ⟨z.1,hn,fsub n z⟩
    have hedge : edge.ncard≤1 := (Set.ncard_le_one fedge).mpr
      (fun i hi j hj => Nat.cast_injective (R:=ℝ) (hi.1.trans hj.1.symm))
    have h : (closedOrders S c x).ncard ≤ core.ncard+1+2*((X.sqrt+1)*(Nat.log 2 X+1)) := calc
      _ ≤ ((core∪edge)∪extra).ncard := Set.ncard_le_ncard cover ((fcore.union fedge).union fext)
      _ ≤ (core∪edge).ncard+extra.ncard := Set.ncard_union_le _ _
      _ ≤ _ := by have := Set.ncard_union_le core edge; have h' := err X; change extra.ncard≤_ at h'; omega
    refine ⟨Set.ncard_le_ncard sub (closedOrders_finite _ _ _),?_⟩
    have eqn : core.ncard+1+2*((X.sqrt+1)*(Nat.log 2 X+1)) =
        core.ncard+(1+2*(X.sqrt+1)*(Nat.log 2 X+1)) := by ring
    dsimp only [exceptionBound]
    exact_mod_cast h.trans_eq eqn
  have hl := lim.add (negligible_exceptions hc)
  rw [add_zero] at hl
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' lim hl
  · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    exact div_le_div_of_nonneg_right (by exact_mod_cast (bounds x).1) (div_nonneg (by linarith) (Real.log_nonneg hx.le))
  · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    rw [←add_div]
    exact div_le_div_of_nonneg_right (bounds x).2 (div_nonneg (by linarith) (Real.log_nonneg hx.le))

theorem primeOutput_closed_asymptotic {m a : ℕ} (hm : 0<m) (pnt : ProgressionPNT a)
    {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (primeOutput m a) c x).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/(2*m))) :=
  closed_bin_of_core _ _ (by rfl) (by intro X; simp) hc (primeOutput_halfOpen_asymptotic hm pnt hc)

theorem secondFamily_asymptotic (pnt : ProgressionPNT 3) {t : ℕ} (ht : 0<t)
    {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (secondFamily t) c x).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/(2*t))) :=
  closed_bin_of_core _ _ (primeOutput_subset_second t) (fun X => secondFamily_error_bound t X ht)
    hc (primeOutput_halfOpen_asymptotic ht pnt hc)

end ButsonTowers.MultiplicativeOrders
