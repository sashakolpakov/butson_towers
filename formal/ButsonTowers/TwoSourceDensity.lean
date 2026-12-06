import ButsonTowers.PrimeReciprocalBlocks
import ButsonTowers.PrimeOutputSieve
import ButsonTowers.AlmostDisjointLayers
import ButsonTowers.SpenceListProducts

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Distinct orders from two independently chosen primes 1 modulo 4. -/
def twoSource (t : ℕ) : Set ℕ :=
  {n | ∃ p q : ℕ, Nat.Prime p ∧ p%4=1 ∧ Nat.Prime q ∧ q%4=1 ∧ n=2*t*(p+1)*(q+1)}

theorem twoSource_orders {t : ℕ} (ht : 0<t) (base : ∀ n∈firstFamily t, HadamardExists n) :
    ∀ n∈twoSource t, HadamardExists n := by
  rintro _ ⟨p,q,hp,hm,hq,hn,rfl⟩
  let P : SpenceChoice := ⟨p,0,hp.isPrimePow,hm⟩
  let Q : SpenceChoice := ⟨q,0,hq.isPrimePow,hn⟩
  have h : HadamardExists (2*t*P.factor) := base _ ⟨p,1,0,hp,by decide,by simpa using hm,by simp [P,SpenceChoice.factor]⟩
  simpa [P,Q,SpenceChoice.factor,mul_assoc] using spence_list_order ht P [Q] h

theorem twoSource_odd_part {n t : ℕ} (h : n∈twoSource t) : ∃ u : ℕ, Odd u ∧ n=8*t*u := by
  obtain ⟨p,q,_,hp,_,hq,rfl⟩ := h
  have ha : Odd ((p+1)/2) := Nat.odd_iff.mpr (by omega)
  have hb : Odd ((q+1)/2) := Nat.odd_iff.mpr (by omega)
  refine ⟨((p+1)/2)*((q+1)/2),ha.mul hb,?_⟩
  have a : p+1=2*((p+1)/2) := by omega
  have b : q+1=2*((q+1)/2) := by omega
  calc
    _ = 2*t*(2*((p+1)/2))*(2*((q+1)/2)) := by rw [←a,←b]
    _ = _ := by ring

theorem twoSource_valuation {n t : ℕ} (ht : 0<t) (h : n∈twoSource t) :
    n.factorization 2=t.factorization 2+3 := by
  obtain ⟨u,hu,rfl⟩ := twoSource_odd_part h
  have un : u≠0 := by rintro rfl; simp at hu
  have hu2 : ¬2∣u := by
    intro hd
    have := Nat.mod_eq_zero_of_dvd hd
    have := Nat.odd_iff.mp hu
    omega
  rw [Nat.factorization_mul (by positivity) un,Nat.factorization_mul (by decide) ht.ne']
  simp [Nat.factorization_eq_zero_of_not_dvd hu2,show (8:ℕ).factorization 2=3 by exact Nat.factorization_pow_self (n := 3) Nat.prime_two,add_comm]

/-- Arbitrarily large lower constants already occur among finite unions
with distinct first inputs chosen before the interval grows. -/
theorem twoSource_asymptotic (pnt : ProgressionPNT 1) (sieve : LinearPairUpperSieve)
    {t : ℕ} (ht : 0<t) {c : ℝ} (hc : 1<c) :
    Tendsto (binRatio (twoSource t) c) atTop atTop := by
  apply tendsto_atTop.2
  intro M
  let k := (c-1)/(4*t)
  have hk : 0<k := div_pos (sub_pos.mpr hc) (by positivity)
  obtain ⟨s,hs,large⟩ := shifted_prime_reciprocals_unbounded pnt (M/k)
  let L (i : ℕ) := primeOutput (2*t*i) 1
  let v (i : ℕ) := k*((1:ℝ)/i)
  have hp : ∀ {i : ℕ}, i∈s → 0 < i := by
    intro i hi
    obtain ⟨p,_,_,rfl⟩ := hs i hi
    simp
  have limits (i : ℕ) (hi : i∈s) : BinDensity (L i) c (v i) := by
    have h := primeOutput_closed_asymptotic (m:=2*t*i) (by have := hp hi; positivity) pnt hc
    change BinDensity (L i) c ((c-1)/(2*((2*t*i:ℕ):ℝ))) at h
    convert h using 1
    dsimp [v,k]; push_cast; ring
  have inter (i) (hi : i∈s) (j) (hj : j∈s) (ne : i≠j) : BinDensity (L i∩L j) c 0 := by
    apply primeOutput_overlap sieve (by have := hp hi; positivity)
      (by have := hp hj; positivity) (Or.inl _) hc
    exact fun h => ne (Nat.eq_of_mul_eq_mul_left (by positivity : 0<2*t) h)
  have h := density_biUnion s L v limits inter
  have exceed : M < ∑ i∈s, v i := by
    dsimp [v]
    rw [←Finset.mul_sum]
    linarith [(div_lt_iff₀ hk).mp large]
  have sub : (⋃ i∈s,L i) ⊆ twoSource t := by
    intro n hn
    obtain ⟨i,hi⟩ := Set.mem_iUnion.mp hn
    obtain ⟨is,ni⟩ := Set.mem_iUnion.mp hi
    obtain ⟨p,hp,hm,rfl⟩ := hs i is
    obtain ⟨q,hq,hn,eqn⟩ := ni
    exact ⟨p,q,hp,hm,hq,hn,by simpa using eqn⟩
  filter_upwards [h.eventually_const_le exceed,eventually_gt_atTop (1:ℝ)] with x hx hpos
  exact hx.trans (binRatio_mono sub c hpos)

end ButsonTowers.MultiplicativeOrders
