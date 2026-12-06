import ButsonTowers.ShortIntervalMatrixClasses
import ButsonTowers.ShortIntervalOrders

namespace ButsonTowers.ShortIntervalMultiplicity
noncomputable section
open ShortIntervalBound ShortIntervalLengths

/-- The counting consequence of Merchant's Theorem 5.2. The matrices here
encode only designs and their isomorphisms. Matrix equivalence is treated
separately. The quantitative input is written without division. -/
def MerchantBound : Prop := ∀ u : ℕ, 2<u →
  (∃ (H : Square (4*u)) (z : Fin (4*u)), Design u H z) →
  ∃ (k : ℕ) (M : Fin k → Square (32*u)) (z : Fin (32*u)),
    (16*u-2).factorial≤2^10*u^3*k ∧ (∀i,Design (8*u) (M i) z) ∧
    ∀ i j, i≠j → ¬Relabel z (M i) (M j)

theorem merchant_matrix_count (merchant : MerchantBound) (u : ℕ) (hu : 2<u)
    (source : HadamardExists (4*u)) :
    (16*u-2).factorial≤2^11*u^3*(32*u)^2*matrixClassCount (32*u) := by
  obtain ⟨H,hH⟩ := source
  let z : Fin (4*u) := ⟨0,by omega⟩
  have des := design_of_hadamard u (normalize H z z) (normalize_hadamard H hH z z) rfl z
    (normalize_row H hH.2.1 z z) (normalize_col H hH.2.1 z z)
  obtain ⟨k,M,o,b,all,distinct⟩ := merchant u hu ⟨_,z,des⟩
  obtain ⟨K,a,hK,sep⟩ := select_classes M o (fun i=> (all i).borderRow)
    (fun i=> (all i).borderCol) distinct
  have final := family_le_class_count (fun i=>M (a i)) (fun i=>(all (a i)).hadamard) sep
  calc
    _ ≤ 2^10*u^3*k := b
    _ ≤ 2^10*u^3*(2*(32*u)^2*K) := by gcongr
    _ = 2^11*u^3*(32*u)^2*K := by ring
    _ ≤ _ := by gcongr

private theorem logStar_le {x y : ℝ} (h:x≤y) : logStar x≤logStar y := by
  unfold logStar
  apply Nat.find_min'
  exact h.trans (le_tower_logStar y)

/-- Apply the short-interval theorem at x/32 and double its matrix twice
to get the source design. This avoids presupposing that the first order
found is divisible by four. -/
theorem merchant_in_short_intervals {κ n₀ : ℕ} (smooth : ThreeLogSmooth κ n₀)
    (merchant : MerchantBound) :
    ∃ C : ℕ, ∀ x : ℝ, 64≤x → ∃ u : ℕ, 2<u ∧ x<(32*u:ℕ) ∧
      ((32*u:ℕ):ℝ)≤x+2^(C*3^logStar x) ∧ HadamardExists (32*u) ∧
      (16*u-2).factorial≤2^11*u^3*(32*u)^2*matrixClassCount (32*u) := by
  obtain ⟨C,gap⟩ := hadamard_orders_in_short_intervals smooth
  refine ⟨C+5,fun x hx => ?_⟩
  obtain ⟨u,src,lo,hi⟩ := gap (x/32) (by linarith)
  have ub : 2<u := by exact_mod_cast (show (2:ℝ)<u by linarith)
  have step : C*3^logStar (x/32)+5≤(C+5)*3^logStar x := by
    have le := Nat.mul_le_mul_left C (Nat.pow_le_pow_right (by decide : 0<3)
      (logStar_le (show x/32≤x by linarith)))
    have pos : 0<(3:ℕ)^logStar x := by positivity
    rw [Nat.add_mul]
    omega
  have had : HadamardExists (32*u) := by simpa using ShortIntervals.dyadic_multiple src 5
  refine ⟨u,ub,by push_cast; linarith,?_,had,merchant_matrix_count merchant u ub ?_⟩
  · have pow : (2:ℝ)^(C*3^logStar (x/32)+5)≤2^((C+5)*3^logStar x) :=
      pow_le_pow_right₀ (by norm_num) step
    rw [pow_add] at pow
    norm_num at pow
    push_cast
    linarith
  · simpa using ShortIntervals.dyadic_multiple src 2

end
end ButsonTowers.ShortIntervalMultiplicity
