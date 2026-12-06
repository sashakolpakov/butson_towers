import ButsonTowers.PrimeFamilyCounts
import Mathlib.Data.Set.Card.Arithmetic
import Mathlib.Order.Interval.Set.Nat
import Mathlib.Topology.Algebra.InfiniteSum.Real

namespace ButsonTowers.MultiplicativeOrders
open scoped BigOperators

def closedOrders (S : Set ℕ) (c x : ℝ) : Set ℕ :=
  {n | n ∈ S ∧ x≤(n:ℝ) ∧ (n:ℝ)≤c*x}

def firstFamilyDoublings (t : ℕ) : Set ℕ := ⋃ d : ℕ, firstFamily (2^d*t)

theorem firstFamily_layer (d t : ℕ) :
    firstFamily (2^d*t)=(fun n : ℕ => 2^d*n) '' firstFamily t := by
  ext n
  constructor
  · rintro ⟨p,j,r,hp,hj,hm,rfl⟩
    exact ⟨_,⟨p,j,r,hp,hj,hm,rfl⟩,by ring⟩
  · rintro ⟨_,⟨p,j,r,hp,hj,hm,rfl⟩,rfl⟩
    exact ⟨p,j,r,hp,hj,hm,by ring⟩

private theorem odd_part {n t : ℕ} (hn : n∈firstFamily t) :
    ∃ m : ℕ, Odd m ∧ n=4*t*m := by
  obtain ⟨p,j,r,_,_,hm,rfl⟩ := hn
  let q := p^j
  change q%4=1 at hm
  have ho : Odd q := Nat.odd_iff.mpr (by omega)
  have hh : Odd ((q+1)/2) := Nat.odd_iff.mpr (by omega)
  have he : q+1=2*((q+1)/2) := by omega
  refine ⟨((q+1)/2)*q^r,hh.mul ho.pow,?_⟩
  change 2*t*(q+1)*q^r = _
  calc
    _=2*t*(2*((q+1)/2))*q^r := by rw [←he]
    _=_ := by ring

private theorem no_lower {a b u v : ℕ} (lt : a<b) (hu : Odd u)
    (he : 2^a*u=2^b*v) : False := by
  have cut : a+(b-a)=b := by omega
  have cancel : u=2^(b-a)*v := Nat.eq_of_mul_eq_mul_left (by positivity : 0<2^a)
    (by rw [←mul_assoc,←pow_add,cut]; exact he)
  have hd : 2∣u := cancel ▸ dvd_mul_of_dvd_left (dvd_pow_self _ (by omega : b-a≠0)) _
  have mzero := Nat.mod_eq_zero_of_dvd hd
  have mone := Nat.odd_iff.mp hu
  omega

theorem firstFamily_layers_disjoint {t : ℕ} (ht : 0<t) {a b : ℕ} (hne : a≠b) :
    Disjoint (firstFamily (2^a*t)) (firstFamily (2^b*t)) := by
  apply Set.disjoint_left.mpr
  intro n ha hb
  obtain ⟨u,hu,ea⟩ := odd_part ha
  obtain ⟨v,hv,eb⟩ := odd_part hb
  have eqn : 2^a*u=2^b*v := Nat.eq_of_mul_eq_mul_left (by positivity : 0<4*t) (by
    calc
      4*t*(2^a*u) = n := by rw [ea]; ring
      _=4*t*(2^b*v) := by rw [eb]; ring)
  rcases lt_or_gt_of_ne hne with h|h
  · exact no_lower h hu eqn
  · exact no_lower h hv eqn.symm

private theorem family_pos {t n : ℕ} (ht : 0<t) (hn : n∈firstFamily t) : 0<n := by
  obtain ⟨p,j,r,hp,_,_,rfl⟩ := hn
  exact Nat.mul_pos (Nat.mul_pos (by omega) (Nat.succ_pos _)) (pow_pos (pow_pos hp.pos _) _)

theorem closedOrders_finite (S : Set ℕ) (c x : ℝ) : (closedOrders S c x).Finite :=
  (Set.finite_le_nat ⌊c*x⌋₊).subset fun _ h => Nat.le_floor h.2.2

theorem firstFamily_trivial_bound {t : ℕ} (ht : 0<t) {c x : ℝ} (hc : 0≤c) (hx : 0≤x) :
    ((closedOrders (firstFamily t) c x).ncard:ℝ) ≤ c*x := by
  have incl : closedOrders (firstFamily t) c x ⊆ Set.Ioc 0 ⌊c*x⌋₊ :=
    fun _ h => ⟨family_pos ht h.1,Nat.le_floor h.2.2⟩
  have h := Set.ncard_le_ncard incl (Set.finite_Ioc _ _)
  rw [Set.ncard_Ioc_nat,Nat.sub_zero] at h
  exact (show ((closedOrders (firstFamily t) c x).ncard:ℝ)≤⌊c*x⌋₊ by exact_mod_cast h).trans
    (Nat.floor_le (mul_nonneg hc hx))

theorem scaled_bin (d : ℕ) (S : Set ℕ) (c x : ℝ) :
    (closedOrders ((fun n : ℕ => 2^d*n) '' S) c x).ncard =
      (closedOrders S c (x/2^d)).ncard := by
  let k := 2^d
  have hk : (0:ℝ)<(k:ℕ) := by dsimp [k]; positivity
  have hset : closedOrders ((fun n : ℕ => 2^d*n) '' S) c x =
      (fun n : ℕ => k*n) '' closedOrders S c (x/(k:ℕ)) := by
    ext n
    constructor
    · rintro ⟨hn,hx,hy⟩
      obtain ⟨m,hm,rfl⟩ := hn
      change x≤((k*m:ℕ):ℝ) at hx
      change ((k*m:ℕ):ℝ)≤c*x at hy
      rw [Nat.cast_mul] at hx hy
      exact ⟨m,⟨hm,(div_le_iff₀ hk).mpr (by linarith),
        by rw [←mul_div_assoc]; exact (le_div_iff₀ hk).mpr (by linarith)⟩,rfl⟩
    · rintro ⟨m,⟨hm,hx,hy⟩,rfl⟩
      rw [←mul_div_assoc] at hy
      refine ⟨⟨m,hm,rfl⟩,?_,?_⟩ <;> push_cast
      · linarith [(div_le_iff₀ hk).mp hx]
      · linarith [(le_div_iff₀ hk).mp hy]
  rw [hset,Set.InjOn.ncard_image]
  · simp [k]
  · intro a _ b _ e
    exact Nat.eq_of_mul_eq_mul_left (by dsimp [k]; positivity) e

theorem firstFamily_bin_scale (d t : ℕ) (c x : ℝ) :
    (closedOrders (firstFamily (2^d*t)) c x).ncard =
      (closedOrders (firstFamily t) c (x/2^d)).ncard := by
  rw [firstFamily_layer,scaled_bin]

theorem firstFamily_doublings_count {t : ℕ} (ht : 0<t) (c x : ℝ) :
    ((closedOrders (firstFamilyDoublings t) c x).ncard:ℝ) =
      ∑' d : ℕ, ((closedOrders (firstFamily (2^d*t)) c x).ncard:ℝ) := by
  classical
  let s (d : ℕ) := closedOrders (firstFamily (2^d*t)) c x
  let K := ⌊c*x⌋₊+1
  have empty (d : ℕ) (hd : K≤d) : s d=∅ := by
    apply Set.eq_empty_iff_forall_notMem.mpr
    rintro n ⟨hn,_,hy⟩
    rw [firstFamily_layer] at hn
    obtain ⟨m,hm,rfl⟩ := hn
    have hp := family_pos ht hm
    have hi := Nat.le_floor hy
    have he : 2^d≤2^d*m := Nat.le_mul_of_pos_right _ hp
    change 2^d*m≤⌊c*x⌋₊ at hi
    have hle : d≤2^d := d.lt_two_pow_self.le
    omega
  have eqn : closedOrders (firstFamilyDoublings t) c x = ⋃ i : Fin K, s i := by
    ext n
    constructor
    · rintro ⟨hm,hx,hy⟩
      obtain ⟨d,hd⟩ := Set.mem_iUnion.mp hm
      have hK : d<K := by
        by_contra! hk
        have bad : n∈s d := ⟨hd,hx,hy⟩
        rw [empty d hk] at bad
        exact bad
      exact Set.mem_iUnion.mpr ⟨⟨d,hK⟩,hd,hx,hy⟩
    · intro h
      obtain ⟨i,hi⟩ := Set.mem_iUnion.mp h
      exact ⟨Set.mem_iUnion.mpr ⟨(i:ℕ),hi.1⟩,hi.2⟩
  have dis : Pairwise (fun i j : Fin K => Disjoint (s i) (s j)) := by
    intro i j h
    exact (firstFamily_layers_disjoint ht (fun e => h (Fin.ext e))).mono
      (fun _ z => z.1) (fun _ z => z.1)
  have card := Set.ncard_iUnion_of_finite (fun i : Fin K => closedOrders_finite _ c x) dis
  rw [eqn,card]
  rw [finsum_eq_sum_of_fintype,Nat.cast_sum,Fin.sum_univ_eq_sum_range (fun d : ℕ => ((s d).ncard : ℝ))]
  symm
  apply tsum_eq_sum
  intro d h
  change ((s d).ncard : ℝ)=0
  simp [empty d (by simpa using h)]

end ButsonTowers.MultiplicativeOrders
