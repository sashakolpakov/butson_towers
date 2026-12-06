import ButsonTowers.ShortIntervalMerchant
import ButsonTowers.ShortIntervalMultiplicityGrowth

namespace ButsonTowers.ShortIntervalMultiplicity
open ShortIntervalLengths ShortIntervalBound

/-- K(n) counts all equivalence classes under independent signed row and
column permutations and transposition. Natural logarithms are used. -/
theorem inequivalent_matrices_in_short_intervals {κ n₀ : ℕ}
    (smooth : ThreeLogSmooth κ n₀) (merchant : MerchantBound) :
    ∃ C : ℕ, ∀ x : ℝ, 64≤x → ∃ n : ℕ, x<n ∧ (n:ℝ)≤x+2^(C*3^logStar x) ∧
      HadamardExists n ∧ (1/2:ℝ)*n*Real.log n-8*n≤Real.log (matrixClassCount n:ℝ) := by
  obtain ⟨C,interval⟩ := merchant_in_short_intervals smooth merchant
  refine ⟨C,fun x hx => ?_⟩
  obtain ⟨u,hu,lb,ub,had,many⟩ := interval x hx
  refine ⟨32*u,lb,ub,had,?_⟩
  simpa using log_count_of_factorial hu many

end ButsonTowers.ShortIntervalMultiplicity
