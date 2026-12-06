import ButsonTowers.TensorRowSections
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

namespace ButsonTowers.TensorRowSections
open Filter Topology Matrix TensorSectionNorm TensorSectionSwitches

/-- Relative gain about the Hadamard scale. It controls every signal and
is independent of the choice of row or column labels. -/
def NearGain {n : ℕ} [NeZero n] (H : Matrix (ZMod n) (ZMod n) ℝ) (δ : ℝ) : Prop :=
  ∀ x : ZMod n → ℝ,
    (1-δ)*Real.sqrt n*size x ≤ size (H *ᵥ x) ∧ size (H *ᵥ x) ≤ (1+δ)*Real.sqrt n*size x

theorem nearGain_switched {n s : ℕ} [NeZero n] (D : Matrix (ZMod n) (ZMod n) ℝ)
    (v : Choices n s) (sign : SignEntries D) {δ : ℝ} (h : NearGain D δ) :
    NearGain (switched D v) (δ + 2*s/Real.sqrt n) := by
  have hn : 0 < (n:ℝ) := Nat.cast_pos.mpr (NeZero.pos n)
  have root : Real.sqrt n ≠ 0 := (Real.sqrt_pos.mpr hn).ne'
  have lo : (1-(δ+2*s/Real.sqrt n))*Real.sqrt n = (1-δ)*Real.sqrt n-2*s := by
    field_simp; ring
  have hi : (1+(δ+2*s/Real.sqrt n))*Real.sqrt n = (1+δ)*Real.sqrt n+2*s := by
    field_simp; ring
  intro x
  rw [lo,hi]
  exact cyclic_gain D v sign h x

/-- Starting with asymptotically isometric sign donors, all private row
choices simultaneously preserve asymptotic isometry when s=o(sqrt n).
Index k denotes width k+1 and avoids a separate zero-width exception. -/
theorem uniform_row_sections
    (D : (k : ℕ) → Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ) (s : ℕ → ℕ) (δ : ℕ → ℝ)
    (sign : ∀ k, SignEntries (D k)) (donor : ∀ᶠ k in atTop, NearGain (D k) (δ k))
    (hd : Tendsto δ atTop (𝓝 0))
    (hs : Tendsto (fun k : ℕ => (s k:ℝ)/Real.sqrt (k+1:ℕ)) atTop (𝓝 0)) :
    ∃ ε : ℕ → ℝ, Tendsto ε atTop (𝓝 0) ∧
      ∀ᶠ k in atTop, ∀ v : Choices (k+1) (s k), NearGain (switched (D k) v) (ε k) := by
  let ε (k : ℕ) := δ k + 2*((s k:ℝ)/Real.sqrt (k+1:ℕ))
  refine ⟨ε,?_,?_⟩
  · simpa [ε] using hd.add (hs.const_mul 2)
  · filter_upwards [donor] with k hk v
    simpa only [ε,mul_div_assoc] using nearGain_switched (D k) v (sign k) hk

end ButsonTowers.TensorRowSections
