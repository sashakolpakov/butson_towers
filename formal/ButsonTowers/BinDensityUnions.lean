import ButsonTowers.DyadicPrimeLayers
import Mathlib.Analysis.SpecialFunctions.Log.Basic

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

noncomputable def binRatio (S : Set ℕ) (c x : ℝ) : ℝ :=
  (closedOrders S c x).ncard/(x/Real.log x)

def BinDensity (S : Set ℕ) (c v : ℝ) : Prop := Tendsto (binRatio S c) atTop (𝓝 v)

theorem binRatio_nonneg (S : Set ℕ) (c : ℝ) {x : ℝ} (hx : 1<x) : 0≤binRatio S c x :=
  div_nonneg (Nat.cast_nonneg _) (div_nonneg (by linarith) (Real.log_nonneg hx.le))

theorem binRatio_mono {S T : Set ℕ} (h : S⊆T) (c : ℝ) {x : ℝ} (hx : 1<x) :
    binRatio S c x≤binRatio T c x := by
  apply div_le_div_of_nonneg_right _ (div_nonneg (by linarith) (Real.log_nonneg hx.le))
  exact_mod_cast Set.ncard_le_ncard (show closedOrders S c x ⊆ closedOrders T c x from
    fun _ z => ⟨h z.1,z.2⟩) (closedOrders_finite T c x)

theorem BinDensity.zero_subset {S T : Set ℕ} {c : ℝ} (ht : BinDensity T c 0) (h : S⊆T) :
    BinDensity S c 0 := by
  exact squeeze_zero' ((eventually_gt_atTop (1:ℝ)).mono (fun _ hx => binRatio_nonneg _ _ hx))
    ((eventually_gt_atTop (1:ℝ)).mono (fun _ hx => binRatio_mono h _ hx)) ht

theorem binRatio_union (S T : Set ℕ) (c x : ℝ) :
    binRatio (S∪T) c x=binRatio S c x+binRatio T c x-binRatio (S∩T) c x := by
  have hu : closedOrders (S∪T) c x=closedOrders S c x∪closedOrders T c x := by
    ext z; simp [closedOrders]
  have hi : closedOrders (S∩T) c x=closedOrders S c x∩closedOrders T c x := by
    ext z; simp [closedOrders]
  have eqn := Set.ncard_union_add_ncard_inter (closedOrders S c x) (closedOrders T c x)
    (closedOrders_finite _ _ _) (closedOrders_finite _ _ _)
  have cast : (((closedOrders S c x∪closedOrders T c x).ncard:ℝ)+
      ((closedOrders S c x∩closedOrders T c x).ncard:ℝ))=
      (closedOrders S c x).ncard+(closedOrders T c x).ncard := by exact_mod_cast eqn
  unfold binRatio
  rw [hu,hi,←add_div,←sub_div]
  congr 1
  linarith

theorem BinDensity.union {S T : Set ℕ} {c v w : ℝ} (hs : BinDensity S c v) (ht : BinDensity T c w)
    (hi : BinDensity (S∩T) c 0) : BinDensity (S∪T) c (v+w) := by
  have h := (hs.add ht).sub hi
  change Tendsto (fun x => binRatio (S∪T) c x) _ _
  simp only [binRatio_union]
  simpa only [sub_zero] using h

theorem BinDensity.zero_union {S T : Set ℕ} {c : ℝ} (hs : BinDensity S c 0) (ht : BinDensity T c 0) :
    BinDensity (S∪T) c 0 := by
  simpa using hs.union ht (hs.zero_subset Set.inter_subset_left)

theorem BinDensity.remainder {S T : Set ℕ} {c v : ℝ} (hs : BinDensity S c v) (ht : BinDensity T c v)
    (inc : T⊆S) : BinDensity (S \ T) c 0 := by
  have eqn (x : ℝ) : binRatio (S \ T) c x=binRatio S c x-binRatio T c x := by
    have hd : closedOrders (S \ T) c x=closedOrders S c x \ closedOrders T c x := by
      ext z
      change ((z∈S ∧ z∉T) ∧ x≤(z:ℝ) ∧ (z:ℝ)≤c*x) ↔
        (z∈S ∧ x≤(z:ℝ) ∧ (z:ℝ)≤c*x) ∧ ¬(z∈T ∧ x≤(z:ℝ) ∧ (z:ℝ)≤c*x)
      tauto
    have h := Set.ncard_sdiff_add_ncard_of_subset (show closedOrders T c x⊆closedOrders S c x from
      fun _ z => ⟨inc z.1,z.2⟩) (closedOrders_finite _ _ _)
    have he : (((closedOrders S c x\closedOrders T c x).ncard:ℝ)+(closedOrders T c x).ncard)=
      (closedOrders S c x).ncard := by exact_mod_cast h
    unfold binRatio
    rw [hd,←sub_div]
    congr 1; linarith
  have h := hs.sub ht
  change Tendsto (fun x => binRatio (S \ T) c x) _ _
  simp only [eqn]
  simpa only [sub_self] using h

theorem BinDensity.remove_negligible {S T : Set ℕ} {c v : ℝ} (hs : BinDensity S c v)
    (hi : BinDensity (S∩T) c 0) : BinDensity (S \ T) c v := by
  have eqn (x : ℝ) : binRatio (S \ T) c x = binRatio S c x-binRatio (S∩T) c x := by
    have u : (S\T) ∪ (S∩T)=S := by ext; simp <;> tauto
    have n : (S\T) ∩ (S∩T)=∅ := by ext; simp <;> tauto
    have h := binRatio_union (S\T) (S∩T) c x
    rw [u,n] at h
    have z : binRatio ∅ c x=0 := by simp [binRatio,closedOrders]
    linarith
  change Tendsto (fun x => binRatio (S \ T) c x) _ _
  simp only [eqn]
  simpa only [sub_zero] using hs.sub hi

end ButsonTowers.MultiplicativeOrders
