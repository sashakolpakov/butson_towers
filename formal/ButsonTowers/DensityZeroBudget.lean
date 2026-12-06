import ButsonTowers.FixedProductsCounting
import ButsonTowers.LinearBinSparsity
import ButsonTowers.SourceClosureBudget

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

private def smallBudget (A : Set ℕ) (J : ℕ) : Set ℕ :=
  ⋃ b∈Finset.range J, ⋃ k∈Finset.range (2*J+2),
    ((fun m : ℕ => 2^(b+2)*m) '' fixedProducts A k)

/-- A bounded product cost allows only finitely many lengths. All remaining
outputs lie in a single progression of arbitrarily large dyadic modulus. -/
theorem sourceClosure_sparse_of_fixed {A : Set ℕ} {c : ℝ} (hc : 1<c)
    (sparse : ∀ k, LinearSparse (fixedProducts A k) c) : LinearSparse (sourceClosure A) c := by
  apply tendsto_order.2
  constructor
  · intro z hz
    filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
    exact hz.trans_le (div_nonneg (Nat.cast_nonneg _) hx.le)
  · intro ε he
    have cpos : 0<c := by linarith
    obtain ⟨J,hJ⟩ := exists_pow_lt_of_lt_one
      (div_pos (half_pos he) cpos) (by norm_num : (1/2:ℝ)<1)
    have tail : c/2^J < ε/2 := by
      have h := (lt_div_iff₀ cpos).mp hJ
      simpa [div_pow,div_eq_mul_inv,mul_comm] using h
    have low : LinearSparse (smallBudget A J) c := by
      apply linearSparse_range_union
      intro b
      exact linearSparse_range_union _ _ (fun k => (sparse k).dyadic (b+2))
    filter_upwards [low.eventually (eventually_lt_nhds (half_pos he)),eventually_gt_atTop (0:ℝ)]
      with x hlow hx
    let P := (fun m : ℕ => 2^J*m) '' Set.Ioi 0
    have inc : closedOrders (sourceClosure A) c x ⊆
        closedOrders (smallBudget A J) c x ∪ closedOrders P c x := by
      rintro n ⟨hn,hx₁,hx₂⟩
      obtain ⟨l,b,hl,eqn,budget⟩ := sourceClosure_budget hn
      by_cases hb : b<J
      · left
        refine ⟨?_,hx₁,hx₂⟩
        refine Set.mem_iUnion.2 ⟨b,Set.mem_iUnion.2 ⟨Finset.mem_range.mpr hb,?_⟩⟩
        refine Set.mem_iUnion.2 ⟨l.length,Set.mem_iUnion.2 ⟨Finset.mem_range.mpr (by omega),?_⟩⟩
        exact ⟨l.prod,⟨l,rfl,hl,rfl⟩,by rw [eqn,pow_add]; ring⟩
      · right
        have p : 0<n := by exact_mod_cast hx.trans_le hx₁
        have d : 2^J∣n := by
          rw [eqn]
          exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_right (pow_dvd_pow 2 (by omega)) 4) _
        obtain ⟨m,rfl⟩ := d
        have hm : 0 < m := Nat.pos_of_mul_pos_left p
        exact ⟨⟨m,hm,rfl⟩,hx₁,hx₂⟩
    have bound := linearBin_cover hx.le inc
    have htail := linearBin_positive_multiples_bound J cpos.le hx
    change linearBin P c x ≤ c/2^J at htail
    linarith

end ButsonTowers.MultiplicativeOrders
