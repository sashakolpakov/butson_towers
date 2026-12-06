import ButsonTowers.ShortIntervalCoveredAssembly
import ButsonTowers.ShortIntervalPairSupports

namespace ButsonTowers.ShortIntervalSymmetric
noncomputable section
open ShortIntervalPairs GroupAlgebra GoethalsSeidel

/-- Heterogeneous pairs of sign words with aggregate aperiodic
autocorrelation concentrated at zero give the finite symmetric bound.
The only external input is the odd-cover theorem for two odd cliques. -/
theorem symmetric_from_word_pairs {s : ℕ} (a : Fin s → ℕ)
    (u v : (i : Fin s) → Fin (a i) → ℚ)
    (us : ∀i j,u i j=1 ∨ u i j= -1) (vs : ∀i j,v i j=1 ∨ v i j= -1)
    (hx : 0<∑i,a i)
    (raw : (∑i,(autocorrelation (u i)+autocorrelation (v i))) =
      Finsupp.single (0:ℤ) ((2:ℚ)*((∑i,a i):ℕ)))
    (cover : OddCliqueCovers) :
    ∃ e≤min (16*s+1) (8*s+9), SymmetricHadamardExists (2^e*(2*(∑i,a i)+1)) := by
  classical
  let x := ∑i,a i
  let β := ZMod 2 × ShortIntervalPairs.Cycle a
  let f (i : Fin (2*s+2)) : β→ℚ := stored (positioned u) (positioned v) ((labelEquiv s).symm i)
  have sizes : Fintype.card β=2*(2*x+1) := by simp [β,ShortIntervalPairs.Cycle,x]
  have occ (t : β) : Occupied f t := by
    obtain ⟨i,hi,hj,off⟩ := occupied u v us vs t
    refine ⟨labelEquiv s i,by simpa [f] using hi,by simpa [f] using hj,?_⟩
    intro j ne
    exact off _ (fun e => ne (by simpa using congrArg (labelEquiv s) e))
  have old := stored_gram (positioned u) (positioned v) (2*(x:ℚ))
    (fun d => by simpa only [positioned,positive_start] using
      cyclic_correlations u v (start a) (2*(x:ℚ)) raw d)
    (by change (Fintype.card β:ℚ)=_; rw [sizes]; push_cast; ring)
  have gram : (∑i,regular (f i)*(regular (f i)).transpose)=(Fintype.card β:ℚ) • 1 := by
    apply Eq.trans _ old
    exact Fintype.sum_equiv (labelEquiv s).symm _ _ (fun i=>rfl)
  let T := reflectedPartition f occ gram
  have zero (i : Fin (2*s+2)) (hi : (i : ℕ) ≥ 2*s) : T.B i = 0 := by
    obtain ⟨k,hk⟩ := singleton_label hi
    have even (t : β) : f i (-t)=f i t := by
      rcases t with ⟨b,c⟩
      have two : -b=b := (by decide +kernel : ∀ z:ZMod 2,-z=z) b
      change f i (-b,-c)=f i (b,c)
      simp [f,hk,stored,layer,coefficientOne,two]
    change regular (fun t => (f i t-f i (-t))/2) * reflection=0
    have vanish : (fun t => (f i t-f i (-t))/2)=(0:β→ℚ) := by funext t; simp [even]
    rw [vanish,regular_zero,zero_mul]
  have pos : 0<s := by
    by_contra! e
    have : s=0 := by omega
    subst s
    simpa using hx
  exact finite_bound_of_reflection pos sizes T zero cover

end
end ButsonTowers.ShortIntervalSymmetric
