import ButsonTowers.TensorRowEntropy

namespace ButsonTowers.TensorConditionedDonors
open Filter Topology Matrix TensorSectionNorm TensorRowSections TensorSectionSwitches

/-- Positive lower and upper Euclidean gains whose ratio is at most 1+u. -/
def Conditioned {n : ℕ} [NeZero n] (D : Matrix (ZMod n) (ZMod n) ℝ) (u : ℝ) : Prop :=
  ∃ a b : ℝ, 0<a ∧ 0<b ∧ b≤(1+u)*a ∧
    ∀ x : ZMod n → ℝ, a*size x≤size (D *ᵥ x) ∧ size (D *ᵥ x)≤b*size x

/-- External existence input in condition-number form, allowing arbitrary
behavior at the finitely many small widths. -/
def AllWidthConditionedSigns : Prop :=
  ∃ u : ℕ → ℝ, Tendsto u atTop (𝓝 0) ∧ ∀ᶠ k in atTop,
    ∃ D : Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ, SignEntries D ∧ Conditioned D (u k)

private theorem size_coordinate {n : ℕ} [NeZero n] (j : ZMod n) :
    size (Pi.single j (1:ℝ))=1 := by
  have e : energy (Pi.single j (1:ℝ))=1 := by
    unfold energy
    rw [Finset.sum_eq_single j]
    · simp
    · intro i _ h; simp [Pi.single_eq_of_ne h]
    · simp
  simp [size,e]

/-- Every column of a sign donor has Euclidean size exactly sqrt(n). -/
theorem sign_column_size {n : ℕ} [NeZero n] (D : Matrix (ZMod n) (ZMod n) ℝ)
    (sign : SignEntries D) (j : ZMod n) : size (D *ᵥ Pi.single j 1)=Real.sqrt n := by
  rw [Matrix.mulVec_single_one,size]
  congr 1
  change (∑ i,(D i j)^2)=(n:ℝ)
  have sq (i : ZMod n) : (D i j)^2=1 := by rcases sign i j with h|h <;> norm_num [h]
  simp [sq,ZMod.card]

/-- Testing a coordinate vector fixes the correct absolute scale for
the gain inequality, even when the supplied condition bound is loose. -/
theorem nearGain_of_conditioned {n : ℕ} [NeZero n] (D : Matrix (ZMod n) (ZMod n) ℝ)
    (sign : SignEntries D) {u : ℝ} (h : Conditioned D u) : NearGain D u := by
  obtain ⟨a,b,ha,_,ratio,gain⟩ := h
  obtain ⟨a0,b0⟩ := gain (Pi.single (0:ZMod n) 1)
  rw [size_coordinate,mul_one,sign_column_size D sign] at a0 b0
  have hu : 0≤u := by
    by_contra! uneg
    nlinarith [mul_neg_of_neg_of_pos uneg ha]
  have lo : (1-u)*Real.sqrt n≤a := by
    nlinarith [mul_nonneg hu (sub_nonneg.mpr a0)]
  have hi : b≤(1+u)*Real.sqrt n := ratio.trans
    (mul_le_mul_of_nonneg_left a0 (by linarith))
  intro x
  have sx : 0≤size x := Real.sqrt_nonneg _
  exact ⟨(mul_le_mul_of_nonneg_right lo sx).trans (gain x).1,
    (gain x).2.trans (mul_le_mul_of_nonneg_right hi sx)⟩

/-- All sufficiently large widths have one family of near-isometric
sign sections with the stated logarithmic count of equivalence classes.
The published donor input only concerns the condition number. -/
theorem conditioned_quarter_sections (source : AllWidthConditionedSigns) :
    ∃ D : (k : ℕ) → Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ,
      (∀k, SignEntries (D k)) ∧
      (∃ ε : ℕ → ℝ, Tendsto ε atTop (𝓝 0) ∧
        ∀ᶠ k in atTop, ∀ v : Choices (k+1) (quarterWidth (k+1)),
          NearGain (switched (D k) v) (ε k)) ∧
      Tendsto (fun k : ℕ => Real.log (switchClassCount (D k) (quarterWidth (k+1))) /
        (((k+1:ℕ):ℝ)^(5/4:ℝ)*Real.log 2)) atTop (𝓝 1) := by
  classical
  obtain ⟨u,limit,available⟩ := source
  let P (k : ℕ) := ∃ D : Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ, SignEntries D ∧ Conditioned D (u k)
  let D (k : ℕ) : Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ :=
    if h : P k then Classical.choose h else fun _ _ => 1
  have signs (k : ℕ) : SignEntries (D k) := by
    by_cases h : P k
    · simpa [D,h] using (Classical.choose_spec h).1
    · simp only [D,dif_neg h]; exact fun _ _ => Or.inl rfl
  have donor : ∀ᶠ k in atTop, NearGain (D k) (u k) := by
    filter_upwards [available] with k hk
    change P k at hk
    apply nearGain_of_conditioned (D k) (signs k)
    simpa only [D,dif_pos hk] using (Classical.choose_spec hk).2
  exact ⟨D,signs,quarter_sections D u signs donor limit⟩

end ButsonTowers.TensorConditionedDonors
