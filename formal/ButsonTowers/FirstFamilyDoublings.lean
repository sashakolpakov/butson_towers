import ButsonTowers.DyadicPrimeLayers
import ButsonTowers.DyadicBinSummation
import ButsonTowers.PrimeFamilyAsymptotics
import ButsonTowers.ShortIntervals

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

theorem firstFamily_doubling_orders {t : ℕ}
    (base : ∀ n ∈ firstFamily t, HadamardExists n) :
    ∀ n ∈ firstFamilyDoublings t, HadamardExists n := by
  intro n hn
  obtain ⟨d,hd⟩ := Set.mem_iUnion.mp hn
  rw [firstFamily_layer] at hd
  obtain ⟨m,hm,rfl⟩ := hd
  exact ShortIntervals.dyadic_multiple (base m hm) d

/-- The first family's complete Sylvester closure has twice the leading
coefficient of the undoubled family, in every fixed-ratio closed interval. -/
theorem firstFamily_doublings_asymptotic (pnt : PrimeNumberTheoremOneFour) {t : ℕ} (ht : 0<t)
    {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (firstFamilyDoublings t) c x).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/(2*t))) := by
  let B (x : ℝ) : ℝ := (closedOrders (firstFamily t) c x).ncard
  let a := (c-1)/(4*t)
  have large : Tendsto (fun x => B x/(x/Real.log x)) atTop (𝓝 a) :=
    firstFamily_asymptotic pnt ht hc
  have layers (d : ℕ) : Tendsto (fun x => B (x/2^d)/(x/Real.log x))
      atTop (𝓝 (a*(1/2:ℝ)^d)) := by
    have he (x : ℝ) : B (x/2^d) = ((closedOrders (firstFamily (2^d*t)) c x).ncard:ℝ) := by
      rw [firstFamily_bin_scale]
    simp only [he]
    have lim := firstFamily_asymptotic pnt (Nat.mul_pos (by positivity : 0<2^d) ht) hc
    change Tendsto (fun x : ℝ => ((closedOrders (firstFamily (2^d*t)) c x).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/(4*((2^d*t:ℕ):ℝ)))) at lim
    convert lim using 2
    dsimp [a]
    push_cast
    rw [one_div_pow]
    ring
  have all := sum_dyadic_bins B (by linarith : 0<c) (fun _ _ => Nat.cast_nonneg _)
    (fun _ h => firstFamily_trivial_bound ht (by linarith) h.le) large layers
  have he (x : ℝ) : ((closedOrders (firstFamilyDoublings t) c x).ncard:ℝ)/(x/Real.log x) =
      ∑' d : ℕ, B (x/2^d)/(x/Real.log x) := by
    rw [firstFamily_doublings_count ht,tsum_div_const]
    congr 1
    apply tsum_congr
    intro d
    rw [firstFamily_bin_scale]
  simp only [he]
  convert all using 2
  dsimp [a]
  ring

end ButsonTowers.MultiplicativeOrders
