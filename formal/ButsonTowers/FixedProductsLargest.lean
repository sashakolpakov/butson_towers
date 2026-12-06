import ButsonTowers.FixedProductsCounting

namespace ButsonTowers.MultiplicativeOrders

private theorem maximal_factor {A : Set ℕ} {k n : ℕ} (h : n∈fixedProducts A (k+1)) :
    ∃ (a : ℕ) (v : Fin k → ℕ), a∈A ∧ (∀i, v i∈A ∧ v i≤a) ∧
      n=a*(∏i,v i) ∧ n≤a^(k+1) := by
  classical
  obtain ⟨l,hl,mem,rfl⟩ := h
  have nonempty : l.toFinset.Nonempty := by
    cases l with
    | nil => simp at hl
    | cons a b => exact ⟨a,by simp⟩
  let a := l.toFinset.max' nonempty
  have ha : a∈l := List.mem_toFinset.mp (l.toFinset.max'_mem nonempty)
  have top (j) (hj : j∈l) : j≤a := l.toFinset.le_max' _ (List.mem_toFinset.mpr hj)
  have length : (l.erase a).length=k := by rw [List.length_erase_of_mem ha,hl]; omega
  have represent (w : List ℕ) (h : w.length=k) : ∃v : Fin k → ℕ, w=List.ofFn v := by
    rw [← h]; exact ⟨w.get,w.ofFn_get.symm⟩
  obtain ⟨v,hv⟩ := represent _ length
  refine ⟨a,v,mem _ ha,?_,?_,?_⟩
  · intro i
    have hi : v i∈l.erase a := by rw [hv]; exact List.mem_ofFn.mpr ⟨i,rfl⟩
    exact ⟨mem _ (List.mem_of_mem_erase hi),top _ (List.mem_of_mem_erase hi)⟩
  · simpa only [hv,Fin.prod_ofFn] using (List.prod_erase ha).symm
  · simpa only [hl] using l.prod_le_pow_card a top

/-- Fix every factor except a largest one. Equal maxima can overcount tuples,
which preserves the upper bound for distinct products. -/
theorem fixedProducts_largest (A : Set ℕ) (positive : ∀a∈A,0<a) {C : ℝ} (cpos : 0<C)
    (thin : ∀ y : ℝ, 1≤y → ((sourceSlice A y).card:ℝ)≤C*y/Real.log (2*y))
    (k : ℕ) {x c : ℝ} (hx : 1<x) (hc : 1<c) :
    ((closedOrders (fixedProducts A (k+1)) c x).ncard:ℝ) ≤
      (C*(c*x)*(k+1)/Real.log x)*sourceReciprocal A (c*x)^k := by
  classical
  let X := c*x
  have hX : 0<X := mul_pos (by linarith) (by linarith)
  let T := Fintype.piFinset (fun _ : Fin k => sourceSlice A X)
  let b (v : Fin k → ℕ) := ∏ i,v i
  let y (v : Fin k → ℕ) := X/(b v : ℝ)
  let pool (v : Fin k → ℕ) := if 1≤y v ∧ x≤(y v)^(k+1)
    then (sourceSlice A (y v)).image (fun a => a*b v) else ∅
  have bpos (v) (hv : v∈T) : 0<b v := Finset.prod_pos fun i _ =>
    positive _ ((mem_sourceSlice hX.le).mp (Fintype.mem_piFinset.mp hv i)).1
  have inc : closedOrders (fixedProducts A (k+1)) c x ⊆ (T.biUnion pool : Finset ℕ) := by
    rintro n ⟨hn,hx',hX'⟩
    obtain ⟨a,v,ha,hm,eqn,hpow⟩ := maximal_factor hn
    have hnp : 0<n := by exact_mod_cast (show 0<(n:ℝ) by linarith)
    have av : a≤n := Nat.le_of_dvd hnp ⟨b v,eqn⟩
    have hv : v∈T := Fintype.mem_piFinset.mpr fun i => (mem_sourceSlice hX.le).mpr
      ⟨(hm i).1,le_trans (by exact_mod_cast (hm i).2.trans av) hX'⟩
    have bp : 0<(b v:ℝ) := by exact_mod_cast bpos _ hv
    have ay : (a:ℝ)≤y v := by
      apply (le_div_iff₀ bp).2
      change (a:ℝ)*↑(∏i,v i)≤c*x
      rw [← Nat.cast_mul,←eqn]; exact hX'
    have yp : 1≤y v := le_trans (by exact_mod_cast positive a ha) ay
    have pw : x≤(y v)^(k+1) := hx'.trans <| (le_trans (by exact_mod_cast hpow) (pow_le_pow_left₀ (Nat.cast_nonneg a) ay _))
    apply Finset.mem_biUnion.mpr ⟨v,hv,?_⟩
    rw [show pool v=(sourceSlice A (y v)).image (fun a => a*b v) from if_pos ⟨yp,pw⟩]
    exact Finset.mem_image.mpr ⟨a,(mem_sourceSlice (by linarith)).mpr ⟨ha,ay⟩,eqn.symm⟩
  have logx := Real.log_pos hx
  let K := C*X*(k+1)/Real.log x
  have pool_bound (v) (hv : v∈T) : ((pool v).card:ℝ)≤K*(b v:ℝ)⁻¹ := by
    have bp : 0<(b v:ℝ) := by exact_mod_cast bpos _ hv
    by_cases h : 1≤y v ∧ x≤(y v)^(k+1)
    · obtain ⟨y1,pw⟩ := h
      have yp : 0<y v := by linarith
      have logy : 0<Real.log (2*y v) := Real.log_pos (by linarith)
      have lx : Real.log x≤(k+1:ℝ)*Real.log (2*y v) := calc
        _ ≤ Real.log ((y v)^(k+1)) := Real.log_le_log (by linarith) pw
        _ = (k+1:ℝ)*Real.log (y v) := by rw [Real.log_pow]; push_cast; rfl
        _ ≤ _ := by gcongr; linarith
      have divle : 1/Real.log (2*y v) ≤ (k+1:ℝ)/Real.log x := by
        rw [div_le_div_iff₀ logy logx]; simpa using lx
      calc
        _ ≤ ((sourceSlice A (y v)).card:ℝ) := by
          rw [show pool v=(sourceSlice A (y v)).image (fun a => a*b v) from if_pos ⟨y1,pw⟩]
          exact_mod_cast Finset.card_image_le
        _ ≤ C*y v/Real.log (2*y v) := thin _ y1
        _ = (C*y v)*(1/Real.log (2*y v)) := by ring
        _ ≤ (C*y v)*((k+1:ℝ)/Real.log x) := mul_le_mul_of_nonneg_left divle (mul_nonneg cpos.le yp.le)
        _ = _ := by dsimp [K,y]; ring
    · rw [show pool v=∅ from if_neg h]; simp only [Finset.card_empty,Nat.cast_zero]
      dsimp [K]; positivity
  calc
    _ ≤ ((T.biUnion pool).card:ℝ) := by
      exact_mod_cast (Set.ncard_le_ncard inc (T.biUnion pool).finite_toSet).trans_eq (Set.ncard_coe_finset _)
    _ ≤ ∑ v ∈ T, ((pool v).card:ℝ) := by exact_mod_cast Finset.card_biUnion_le
    _ ≤ ∑ v ∈ T, K*(b v:ℝ)⁻¹ := Finset.sum_le_sum pool_bound
    _ = _ := by
      rw [← Finset.mul_sum]
      congr 1
      rw [sourceReciprocal,Finset.sum_pow']
      apply Finset.sum_congr rfl
      intro v _
      simp only [b,Nat.cast_prod,Finset.prod_inv_distrib]

end ButsonTowers.MultiplicativeOrders
