import ButsonTowers.ResiduePrimeBins
import ButsonTowers.BinDensityUnions

namespace ButsonTowers.MultiplicativeOrders
open Filter Asymptotics Topology

def linearPairUpTo (a b : ℕ) (x : ℝ) : Set ℕ :=
  {h | (h:ℝ)≤x ∧ Nat.Prime (a*h-1) ∧ Nat.Prime (b*h-1)}

/-- The standard upper-bound sieve for two nonproportional fixed linear
forms, specialized to the primitive forms a*h−1, b*h−1. -/
def LinearPairUpperSieve : Prop := ∀ a b : ℕ, 0<a → 0<b → a≠b →
  (fun x : ℝ => ((linearPairUpTo a b x).ncard:ℝ)) =O[atTop] (fun x => x/(Real.log x)^2)

private theorem linearPair_negligible (sieve : LinearPairUpperSieve) {A B : ℕ}
    (ha : 0<A) (hb : 0<B) (ne : A≠B) {c : ℝ} (hc : 0<c) :
    Tendsto (fun x : ℝ => ((linearPairUpTo A B (c*x)).ncard:ℝ)/(x/Real.log x)) atTop (𝓝 0) := by
  obtain ⟨C,_,bound⟩ := (sieve A B ha hb ne).exists_pos
  have small : Tendsto (fun x : ℝ => ((linearPairUpTo A B x).ncard:ℝ)/(x/Real.log x)) atTop (𝓝 0) := by
    have hi : Tendsto (fun x : ℝ => C/Real.log x) atTop (𝓝 0) := tendsto_const_nhds.div_atTop Real.tendsto_log_atTop
    apply squeeze_zero' _ _ hi
    · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
      exact div_nonneg (Nat.cast_nonneg _) (div_nonneg (by linarith) (Real.log_nonneg hx.le))
    · filter_upwards [bound.bound,eventually_gt_atTop (1:ℝ)] with x h hx
      have hp : 0<x := by linarith
      have hl := Real.log_pos hx
      change ‖((linearPairUpTo A B x).ncard:ℝ)‖ ≤ C*‖x/(Real.log x)^2‖ at h
      simp only [Real.norm_eq_abs,abs_of_nonneg (show (0:ℝ)≤(linearPairUpTo A B x).ncard from Nat.cast_nonneg _),
        abs_of_nonneg (div_nonneg hp.le (sq_nonneg _))] at h
      calc
        _ ≤ C*(x/(Real.log x)^2)/(x/Real.log x) := div_le_div_of_nonneg_right h (div_nonneg hp.le hl.le)
        _ = C/Real.log x := by field_simp [hp.ne',hl.ne']
  have hy : Tendsto (fun x : ℝ => c*x) atTop atTop := by
    apply tendsto_atTop.2
    intro b
    filter_upwards [eventually_ge_atTop (b/c)] with x hx
    linarith [(div_le_iff₀ hc).mp hx]
  have rat : Tendsto (fun x : ℝ => (c*x)/x) atTop (𝓝 c) := by
    apply tendsto_const_nhds.congr'
    filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
    field_simp
  have h := (small.comp hy).mul (pnt_scale hc rat hy)
  rw [zero_mul] at h
  apply h.congr'
  filter_upwards [eventually_gt_atTop (1:ℝ),hy.eventually (eventually_gt_atTop (1:ℝ))] with x hx hcx
  change 1<c*x at hcx
  change (((linearPairUpTo A B (c*x)).ncard:ℝ)/(c*x/Real.log (c*x)))*
    ((c*x/Real.log (c*x))/(x/Real.log x))=_
  field_simp [(Real.log_pos hx).ne',(Real.log_pos hcx).ne',hc.ne',show x≠0 by linarith]

private theorem core_overlap_bound {m n a b : ℕ} (hm : 0<m) (hn : 0<n) (mx : m≠n) (c x : ℝ) :
    ∃ A B : ℕ, A=Nat.lcm m n/m ∧ B=Nat.lcm m n/n ∧ 0<A ∧ 0<B ∧ A≠B ∧
      (closedOrders (primeOutput m a∩primeOutput n b) c x).ncard ≤ (linearPairUpTo A B (c*x)).ncard := by
  classical
  let L := Nat.lcm m n
  let A := L/m
  let B := L/n
  have hl : 0<L := Nat.lcm_pos hm hn
  have ma : m*A=L := Nat.mul_div_cancel' (Nat.dvd_lcm_left m n)
  have nb : n*B=L := Nat.mul_div_cancel' (Nat.dvd_lcm_right m n)
  have ha : 0<A := Nat.pos_of_ne_zero (fun h => hl.ne' (by rw [←ma,h,mul_zero]))
  have hb : 0<B := Nat.pos_of_ne_zero (fun h => hl.ne' (by rw [←nb,h,mul_zero]))
  have hne : A≠B := by
    intro eqn
    apply mx
    rw [←eqn] at nb
    exact Nat.eq_of_mul_eq_mul_right ha (ma.trans nb.symm)
  refine ⟨A,B,rfl,rfl,ha,hb,hne,?_⟩
  let s := linearPairUpTo A B (c*x)
  have fs : s.Finite := (Set.finite_le_nat ⌊c*x⌋₊).subset (fun _ h => Nat.le_floor h.1)
  have incl : closedOrders (primeOutput m a∩primeOutput n b) c x ⊆ (fun k : ℕ => L*k) '' s := by
    rintro z ⟨⟨⟨p,hp,_,ep⟩,⟨q,hq,_,eqn⟩⟩,_,hx⟩
    obtain ⟨k,hk⟩ := Nat.lcm_dvd (show m∣z from ⟨p+1,ep⟩) (show n∣z from ⟨q+1,eqn⟩)
    change z=L*k at hk
    have pe : p+1=A*k := Nat.eq_of_mul_eq_mul_left hm (by rw [←mul_assoc,ma,←hk,ep])
    have qe : q+1=B*k := Nat.eq_of_mul_eq_mul_left hn (by rw [←mul_assoc,nb,←hk,eqn])
    have kle : k≤z := hk ▸ Nat.le_mul_of_pos_left _ hl
    exact ⟨k,⟨(show (k:ℝ)≤z by exact_mod_cast kle).trans hx,by rwa [←pe,Nat.add_sub_cancel],
      by rwa [←qe,Nat.add_sub_cancel]⟩,hk.symm⟩
  exact (Set.ncard_le_ncard incl (fs.image _)).trans (Set.ncard_image_le fs)

theorem primeOutput_overlap (sieve : LinearPairUpperSieve) {m n a b : ℕ} (hm : 0<m) (hn : 0<n)
    (different : m≠n ∨ a≠b) {c : ℝ} (hc : 1<c) : BinDensity (primeOutput m a∩primeOutput n b) c 0 := by
  by_cases eqn : m=n
  · subst n
    have ab : a≠b := different.resolve_left (by simp)
    have empty : primeOutput m a∩primeOutput m b=∅ := by
      apply Set.eq_empty_iff_forall_notMem.mpr
      rintro z ⟨⟨p,_,hp,ep⟩,⟨q,_,hq,eqn⟩⟩
      have := Nat.eq_of_mul_eq_mul_left hm (ep.symm.trans eqn)
      have same : p=q := by omega
      exact ab (hp.symm.trans (same ▸ hq))
    rw [empty]
    change Tendsto (fun x => binRatio ∅ c x) _ _
    simp [binRatio,closedOrders]
  · let A := Nat.lcm m n/m
    let B := Nat.lcm m n/n
    obtain ⟨_,_,rfl,rfl,ha,hb,hne,_⟩ := core_overlap_bound (a:=a) (b:=b) hm hn eqn c 0
    have hz := linearPair_negligible sieve ha hb hne (by linarith : 0<c)
    apply squeeze_zero' _ _ hz
    · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
      exact binRatio_nonneg _ _ hx
    · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
      obtain ⟨_,_,rfl,rfl,_,_,_,bound⟩ := core_overlap_bound (a:=a) (b:=b) hm hn eqn c x
      exact div_le_div_of_nonneg_right (by exact_mod_cast bound) (div_nonneg (by linarith) (Real.log_nonneg hx.le))

end ButsonTowers.MultiplicativeOrders
