import ButsonTowers.BinDensityUnions
import Mathlib.Order.Disjointed

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

theorem negligible_biUnion (s : Finset ℕ) (A : ℕ → Set ℕ) {c : ℝ}
    (h : ∀ i∈s, BinDensity (A i) c 0) : BinDensity (⋃ i∈s, A i) c 0 := by
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.notMem_empty,Set.iUnion_of_empty,Set.iUnion_empty]
    change Tendsto (fun x => binRatio ∅ c x) _ _
    simp [binRatio,closedOrders]
  | insert a s ha ih =>
    rw [Finset.set_biUnion_insert]
    exact (h a (Finset.mem_insert_self _ _)).zero_union (ih (fun i hi => h i (Finset.mem_insert_of_mem hi)))

/-- Fixed finite unions add their leading coefficients whenever pairwise
intersections are negligible at the counting scale. -/
theorem density_biUnion (s : Finset ℕ) (A : ℕ → Set ℕ) (v : ℕ → ℝ) {c : ℝ}
    (h : ∀ i∈s, BinDensity (A i) c (v i))
    (overlap : ∀ i∈s, ∀ j∈s, i≠j → BinDensity (A i∩A j) c 0) :
    BinDensity (⋃ i∈s, A i) c (∑ i∈s, v i) := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty,Finset.notMem_empty,Set.iUnion_of_empty,Set.iUnion_empty]
    change Tendsto (fun x => binRatio ∅ c x) _ _
    simp [binRatio,closedOrders]
  | insert a s ha ih =>
    rw [Finset.set_biUnion_insert,Finset.sum_insert ha]
    apply (h a (by simp)).union
    · apply ih (fun i hi => h i (by simp [hi]))
      intro i hi j hj ne
      exact overlap i (by simp [hi]) j (by simp [hj]) ne
    · have hz := negligible_biUnion s (fun i => A a∩A i) (fun i hi =>
        overlap a (by simp) i (by simp [hi]) (fun e => ha (e ▸ hi)))
      apply hz.zero_subset
      rintro n ⟨hn,hn'⟩
      obtain ⟨i,hi⟩ := Set.mem_iUnion.mp hn'
      obtain ⟨hm,hh⟩ := Set.mem_iUnion.mp hi
      exact Set.mem_iUnion.mpr ⟨i,Set.mem_iUnion.mpr ⟨hm,hn,hh⟩⟩

/-- Removing all earlier labels preserves each layer's leading coefficient
if every distinct pair has negligible intersection. -/
theorem disjointed_bin_density (L : ℕ → Set ℕ) {c a : ℝ} (d : ℕ) (ld : BinDensity (L d) c a)
    (inter : ∀ j, j<d → BinDensity (L d∩L j) c 0) : BinDensity (disjointed L d) c a := by
  let U : Set ℕ := ⋃ j∈Finset.range d, L j
  have h : BinDensity (⋃ j∈Finset.range d, L d∩L j) c 0 :=
    negligible_biUnion _ _ (fun j hj => inter j (Finset.mem_range.mp hj))
  have hi : BinDensity (L d∩U) c 0 := by
    apply h.zero_subset
    rintro n ⟨hd,hn⟩
    obtain ⟨j,hj⟩ := Set.mem_iUnion.mp hn
    obtain ⟨hj',hh⟩ := Set.mem_iUnion.mp hj
    exact Set.mem_iUnion.mpr ⟨j,Set.mem_iUnion.mpr ⟨hj',hd,hh⟩⟩
  have he : disjointed L d = L d \ U := by
    rw [disjointed_eq_inter_compl]
    ext n
    simp [U,Set.mem_sdiff]
  rw [he]
  exact ld.remove_negligible hi

/-- Decompose a closed interval into disjoint layers when only the first K
layers can meet that particular interval. K can depend on x. -/
theorem partitioned_bin_count (L : ℕ → Set ℕ) (c x : ℝ) (K : ℕ)
    (empty : ∀ d, K≤d → closedOrders (L d) c x=∅) :
    ((closedOrders (⋃ d, L d) c x).ncard:ℝ) =
      ∑' d : ℕ, ((closedOrders (disjointed L d) c x).ncard:ℝ) := by
  classical
  let s (d : ℕ) := closedOrders (disjointed L d) c x
  have vacant (d) (hk : K≤d) : s d=∅ := by
    apply Set.eq_empty_iff_forall_notMem.mpr
    intro n hn
    have h : n ∈ closedOrders (L d) c x := ⟨disjointed_le L d hn.1,hn.2⟩
    rw [empty d hk] at h
    exact h
  have eqn : closedOrders (⋃ d,L d) c x = ⋃ i : Fin K, s i := by
    rw [←iUnion_disjointed (f:=L)]
    ext n
    constructor
    · rintro ⟨hm,hx,hy⟩
      obtain ⟨d,hd⟩ := Set.mem_iUnion.mp hm
      have hK : d<K := by
        by_contra! hk
        have bad : n∈s d := ⟨hd,hx,hy⟩
        rw [vacant d hk] at bad
        exact bad
      exact Set.mem_iUnion.mpr ⟨⟨d,hK⟩,hd,hx,hy⟩
    · intro h
      obtain ⟨i,hi⟩ := Set.mem_iUnion.mp h
      exact ⟨Set.mem_iUnion.mpr ⟨(i:ℕ),hi.1⟩,hi.2⟩
  have dis : Pairwise (fun i j : Fin K => Disjoint (s i) (s j)) := by
    intro i j neq
    exact (disjoint_disjointed L (fun h => neq (Fin.ext h))).mono (fun _ z => z.1) (fun _ z => z.1)
  have card := Set.ncard_iUnion_of_finite (fun i : Fin K => closedOrders_finite _ c x) dis
  rw [eqn,card,finsum_eq_sum_of_fintype,Nat.cast_sum,Fin.sum_univ_eq_sum_range (fun d : ℕ => ((s d).ncard:ℝ))]
  symm
  apply tsum_eq_sum
  intro d h
  change ((s d).ncard:ℝ)=0
  simp [vacant d (by simpa using h)]

end ButsonTowers.MultiplicativeOrders
