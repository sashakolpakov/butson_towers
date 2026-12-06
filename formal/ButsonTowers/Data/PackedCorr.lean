import ButsonTowers.Data.RowChecks

namespace ButsonTowers.Data

/-- Kernel checked equality at the occupied positions transports a periodic
correlation certificate. Packed sign words make repeated lookups inexpensive,
while the mathematical matrix can still use its original literal rows. -/
theorem checkQuadCorr_congr {p : ℕ} (hp : 0<p) (a b : Fin 4 → ℕ → ℤ)
    (h : ∀ x : Fin p, ∀ i, a i x.val = b i x.val) (w : ℤ) :
    checkQuadCorr p a w = checkQuadCorr p b w := by
  have same : ∀ s, quadCorr p a s = quadCorr p b s := by
    intro s
    simp only [quadCorr, natSum_eq_sum_range]
    apply Finset.sum_congr rfl
    intro x hx
    have h₁ := h ⟨x, Finset.mem_range.mp hx⟩
    have h₂ := h ⟨(x+s)%p, Nat.mod_lt _ hp⟩
    simp only [Fin.val_mk] at h₁ h₂
    simp only [quadDot, h₁, h₂]
  simp only [checkQuadCorr, same]

def packedRow (words : Fin 4 → ℕ) (i : Fin 4) (x : ℕ) : ℤ :=
  if (words i).testBit x then -1 else 1

end ButsonTowers.Data
