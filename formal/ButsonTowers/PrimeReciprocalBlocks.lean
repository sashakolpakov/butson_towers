import ButsonTowers.ResiduePrimeBins
import Mathlib.Analysis.PSeries

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Positive mass on the prime-counting scale in each dyadic interval
forces the finite reciprocal sums to be arbitrarily large. -/
theorem shifted_prime_reciprocals_unbounded (pnt : ProgressionPNT 1) (M : ℝ) :
    ∃ s : Finset ℕ, (∀ n∈s, n∈primeOutput 1 1) ∧ M<∑ n∈s, (1:ℝ)/n := by
  classical
  let A := primeOutput 1 1
  let shell (j : ℕ) := orderBin A ((2:ℝ)^j) (2*(2:ℝ)^j)
  have finite (j : ℕ) : (shell j).Finite :=
    (Set.finite_le_nat ⌊2*(2:ℝ)^j⌋₊).subset fun _ h => Nat.le_floor h.2.2
  let F (j : ℕ) := (finite j).toFinset
  have memF {n j : ℕ} : n∈F j ↔ n∈shell j := (finite _).mem_toFinset
  have limit := primeOutput_halfOpen_asymptotic (m:=1) (by decide) pnt (c:=2) (by norm_num)
  have lim : Tendsto (fun x : ℝ => ((orderBin A x (2*x)).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 (1/2:ℝ)) := by norm_num at limit ⊢; exact limit
  have lower := lim.eventually_const_le (by norm_num : (1:ℝ)/4<1/2)
  have ev := (tendsto_pow_atTop_atTop_of_one_lt (by norm_num : (1:ℝ)<2)).eventually lower
  obtain ⟨J,hJ⟩ := eventually_atTop.mp ev
  let j0 := J+1
  have oneShell (i : ℕ) : (1:ℝ)/((i+j0:ℕ):ℝ) ≤ 8*(∑ n∈F (i+j0), (1:ℝ)/n) := by
    let j := i+j0
    have jp : 0<j := by dsimp [j,j0]; omega
    have hp : (0:ℝ)<2^j := by positivity
    have log2 := Real.log_pos (by norm_num : (1:ℝ)<2)
    have logBound : Real.log 2≤1 := by linarith [Real.log_le_sub_one_of_pos (by norm_num : (0:ℝ)<2)]
    have hjr : (0:ℝ)<j := by exact_mod_cast jp
    have count := hJ j (by dsimp [j,j0]; omega)
    change 1/4 ≤ ((shell j).ncard:ℝ)/((2:ℝ)^j/Real.log (2^j)) at count
    rw [Real.log_pow] at count
    have hc := (le_div_iff₀ (div_pos hp (mul_pos hjr log2))).mp count
    have ec : (shell j).ncard=(F j).card := Set.ncard_eq_toFinset_card _ (finite _)
    rw [ec] at hc
    have small : ((F j).card:ℝ)/(2*2^j) ≤ ∑ n∈F j, (1:ℝ)/n := calc
      _ = ∑ _n∈F j, 1/(2*2^j:ℝ) := by simp [div_eq_mul_inv]
      _ ≤ _ := by
        apply Finset.sum_le_sum
        intro n hn
        have hx := (memF.mp hn).2
        exact one_div_le_one_div_of_le (hp.trans hx.1) hx.2
    have lb : 1/((j:ℝ)*Real.log 2) ≤ 8*(((F j).card:ℝ)/(2*2^j)) := by
      have eqn : 1/((j:ℝ)*Real.log 2) = (1/4*(2^j/((j:ℝ)*Real.log 2)))*(4/2^j) := by
        field_simp
      rw [eqn]
      calc
        _ ≤ ((F j).card:ℝ)*(4/2^j) := mul_le_mul_of_nonneg_right hc (by positivity)
        _ = _ := by ring
    calc
      1/(j:ℝ) ≤ 1/((j:ℝ)*Real.log 2) :=
        one_div_le_one_div_of_le (mul_pos hjr log2) (by nlinarith [mul_le_mul_of_nonneg_left logBound hjr.le])
      _ ≤ _ := lb.trans (by linarith [small])
  have separate {a b : ℕ} (lt : a<b) : Disjoint (F a) (F b) := by
    apply Finset.disjoint_left.mpr
    intro n h1 h2
    have hi := (memF.mp h1).2.2
    have lo := (memF.mp h2).2.1
    have cutoff : (2:ℝ)^(a+1)≤2^b := pow_le_pow_right₀ (by norm_num) lt
    rw [pow_succ'] at cutoff
    linarith
  by_contra! bounded
  have bs (N : ℕ) : (∑ i∈Finset.range N, (1:ℝ)/((i+j0:ℕ):ℝ)) ≤ 8*M := by
    let G (i : ℕ) := F (i+j0)
    have dis : (Finset.range N : Set ℕ).PairwiseDisjoint G := by
      intro i _ j _ neq
      rcases lt_or_gt_of_ne neq with lt|lt
      · exact separate (Nat.add_lt_add_right lt j0)
      · exact (separate (Nat.add_lt_add_right lt j0)).symm
    have subset : ∀ n∈(Finset.range N).biUnion G, n∈A := by
      intro n hn
      obtain ⟨i,_,hi⟩ := Finset.mem_biUnion.mp hn
      exact (memF.mp hi).1
    have h := bounded ((Finset.range N).biUnion G) subset
    rw [Finset.sum_biUnion dis] at h
    calc
      _ ≤ ∑ i∈Finset.range N, 8*(∑ n∈G i,(1:ℝ)/n) := Finset.sum_le_sum fun i _ => oneShell i
      _ = 8*∑ i∈Finset.range N, ∑ n∈G i,(1:ℝ)/n := by rw [Finset.mul_sum]
      _ ≤ _ := by linarith
  have sum := summable_of_sum_range_le (fun i : ℕ => by positivity : ∀ i : ℕ, 0≤(1:ℝ)/((i+j0:ℕ):ℝ)) bs
  exact Real.not_summable_one_div_natCast ((_root_.summable_nat_add_iff (f:=fun i : ℕ => (1:ℝ)/i) j0).mp sum)

end ButsonTowers.MultiplicativeOrders
