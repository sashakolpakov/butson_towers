import ButsonTowers.FixedProductsSparse
import ButsonTowers.DensityZeroBudget
import ButsonTowers.AdmissibleProportion

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- The stated completed-matrix product closure occupies o(x) integer orders in
[x,cx] whenever its positive normalized source set satisfies the manuscript's
upper count. The result counts distinct orders regardless of expression depth. -/
theorem sourceClosure_density_zero (A : Set ℕ) (positive : ∀ a∈A, 0<a)
    (thin : ThinSources A) {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (sourceClosure A) c x).ncard:ℝ)/x)
      atTop (𝓝 0) :=
  sourceClosure_sparse_of_fixed hc (fun k => fixedProducts_sparse A positive thin k hc)

/-- The denominator is exactly the number of positive multiples of four in
the same closed interval, including both endpoints. -/
theorem sourceClosure_admissible_proportion (A : Set ℕ) (positive : ∀ a∈A, 0<a)
    (thin : ThinSources A) {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (sourceClosure A) c x).ncard:ℝ)/
      (closedOrders admissibleMultiples c x).ncard) atTop (𝓝 0) :=
  LinearSparse.admissible_proportion (sourceClosure_density_zero A positive thin hc) hc

end ButsonTowers.MultiplicativeOrders
