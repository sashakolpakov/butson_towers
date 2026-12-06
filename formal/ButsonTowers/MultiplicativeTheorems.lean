import ButsonTowers.FordCounting
import ButsonTowers.CompletedMatrixProducts
import ButsonTowers.OrthogonalProducts
import ButsonTowers.PaleyOrders

namespace ButsonTowers.MultiplicativeOrders
open Asymptotics Filter

theorem binary_rule : MatrixProductRule 2 1 := by
  intro l hl hv
  obtain ⟨a,b,rfl⟩ := List.length_eq_two.mp hl
  have ha := hv a (by simp)
  have hb := hv b (by simp)
  simpa [mul_assoc] using OrthogonalProducts.binary ha.1 hb.1 ha.2 hb.2

theorem four_rule : MatrixProductRule 4 2 := by
  intro l hl hv
  obtain ⟨a,b,c,d,rfl⟩ := List.length_eq_four.mp hl
  have ha := hv a (by simp)
  have hb := hv b (by simp)
  have hc := hv c (by simp)
  have hd := hv d (by simp)
  simpa [mul_assoc] using OrthogonalProducts.four ha.1 hb.1 hc.1 hd.1 ha.2 hb.2 hc.2 hd.2

/-- The only external matrix theorem here is the twelve-input product. -/
theorem optimal_product_from_twelve (twelve : MatrixProductRule 12 7) (a : List ℕ)
    (ha : 0<a.length) (hv : ValidInputs a) :
    HadamardExists (4*2^((7*(a.length-1)+10)/11)*a.prod) :=
  optimal_hadamard_product binary_rule four_rule twelve a ha hv

/-- Each integer in the shifted-prime family gives an actual matrix,
unconditionally from any positive seed divisible by four. -/
theorem fixed_seed_orders {h n : ℕ} (hh : 0<h) (h4 : 4∣h) (base : HadamardExists h)
    (hn : n ∈ ScaledOrders h) : HadamardExists n :=
  hadamard_of_mem_scaledOrders (fun _ => PaleyOrders.odd_prime)
    (fun _ _ => OrthogonalProducts.binary) hh h4 base hn

/-- The precise fixed-interval theorem for every admissible seed with the
published analytic estimates as its sole external mathematical ingredient. -/
theorem fixed_seed_ford {θ C D : ℝ} (ht : θ<1) (ford : FordEstimates θ C D)
    {h : ℕ} (hh : 0<h) (h4 : 4∣h) (base : HadamardExists h) :
    (∀ n ∈ ScaledOrders h, HadamardExists n) ∧
    ∀ c : ℝ, 1<c → (fun x : ℝ => closedCount h x (c*x)) =Θ[atTop] fordBenchmark C D :=
  ⟨fun _ => fixed_seed_orders hh h4 base, fun _ => ford_interval_from_general_estimates ht ford hh⟩

end ButsonTowers.MultiplicativeOrders
