import ButsonTowers.SpenceListProducts
import ButsonTowers.MultiplicativeTheorems
import ButsonTowers.UniformSpence
import ButsonTowers.FirstFamilyDoublings
import ButsonTowers.Data.T631
import ButsonTowers.Data.Williamson.Chunk0

/-! The two fixed designs in the multiplicative-functions manuscript. -/
namespace ButsonTowers.MultiplicativeOrders
open Filter Asymptotics Topology

theorem design_seed {h : ℕ} (hs : h=2524 ∨ h=7572) : HadamardExists h := by
  rcases hs with rfl | rfl
  · have h : AmicableQuad Data.williamson1 (4*(Fintype.card (ZMod 1):ℚ)) := by
      simpa using (show AmicableQuad Data.williamson1 (4*(1:ℚ)) from
        ⟨Data.williamson1_sign,Data.williamson1_amicable,Data.williamson1_norm⟩)
    simpa using exists_from_t Data.t631 Data.t631_corr Data.t631_onehot _ h
  · have h : AmicableQuad Data.williamson3 (4*(Fintype.card (ZMod 3):ℚ)) := by
      simpa using (show AmicableQuad Data.williamson3 (4*(3:ℚ)) from
        ⟨Data.williamson3_sign,Data.williamson3_amicable,Data.williamson3_norm⟩)
    simpa using exists_from_t Data.t631 Data.t631_corr Data.t631_onehot _ h

theorem two_design_shifted_prime_orders {θ C D : ℝ} (ht : θ<1) (ford : FordEstimates θ C D)
    {h : ℕ} (hs : h=2524 ∨ h=7572) :
    (∀ n ∈ ScaledOrders h, HadamardExists n) ∧
    ∀ c : ℝ, 1<c → (fun x : ℝ => closedCount h x (c*x)) =Θ[atTop] fordBenchmark C D := by
  apply fixed_seed_ford ht ford
  · rcases hs with rfl|rfl <;> decide
  · rcases hs with rfl|rfl <;> decide
  · exact design_seed hs

/-- Membership in the same first-family set whose cardinality is counted
gives a real Hadamard matrix from the verified periodic design of order 631. -/
theorem first_design_order {n : ℕ} (hn : n ∈ firstFamily 631) : HadamardExists n := by
  obtain ⟨p,e,r,hp,he,hmod,rfl⟩ := hn
  have hq : IsPrimePow (p^e) := (isPrimePow_nat_iff _).2 ⟨p,e,hp,he,rfl⟩
  exact uniform_spence hq hmod r

theorem first_design_count (pnt : PrimeNumberTheoremOneFour) {c : ℝ} (hc : 1<c) :
    (∀ n ∈ firstFamily 631, HadamardExists n) ∧
    Tendsto (fun x : ℝ => ({n : ℕ | n ∈ firstFamily 631 ∧ x≤(n:ℝ) ∧ (n:ℝ)≤c*x}.ncard:ℝ)
      /(x/Real.log x)) atTop (𝓝 ((c-1)/2524)) := by
  exact ⟨fun _ => first_design_order, by
    have h := firstFamily_asymptotic pnt (t:=631) (by decide) hc
    norm_num at h ⊢
    exact h⟩

/-- The Sylvester-doubled first family for the same literal design. -/
theorem doubled_first_design_count (pnt : PrimeNumberTheoremOneFour) {c : ℝ} (hc : 1<c) :
    (∀ n ∈ firstFamilyDoublings 631, HadamardExists n) ∧
    Tendsto (fun x : ℝ => ((closedOrders (firstFamilyDoublings 631) c x).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/1262)) := by
  refine ⟨firstFamily_doubling_orders (fun _ => first_design_order),?_⟩
  have h := firstFamily_doublings_asymptotic pnt (t:=631) (by decide) hc
  norm_num at h ⊢
  exact h

/-- The single-design products of the first manuscript theorem, for the
certified 631 source and any nonempty list of prime powers and stages. -/
theorem fixed_design_list_orders (c : SpenceChoice) (rest : List SpenceChoice) :
    HadamardExists (2*631*((c::rest).map SpenceChoice.factor).prod) ∧
    ∀ _ : MatrixProductRule 12 7,
      HadamardExists (4*2^((7*rest.length+10)/11)*631*
        ((c::rest).map SpenceChoice.width).prod) := by
  have h : HadamardExists (2*631*c.factor) := by
    simpa [SpenceChoice.factor,mul_assoc] using uniform_spence c.primePower c.residue c.stage
  exact ⟨spence_list_order (by decide) c rest h,
    fun twelve => spence_list_optimal twelve (by decide) c rest h⟩

end ButsonTowers.MultiplicativeOrders
