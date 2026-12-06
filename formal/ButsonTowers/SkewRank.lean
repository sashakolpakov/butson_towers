import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Data.ZMod.Basic

namespace ButsonTowers.SkewRank
open Matrix
set_option maxHeartbeats 400000

/-- Over a field, a matrix orthogonal to its transpose whose symmetric part
is a nonzero scalar identity has rank exactly half its order. -/
theorem twice_rank {F ι : Type*} [Field F] [Fintype ι] [DecidableEq ι]
    (H : Matrix ι ι F) {c : F} (hc : c ≠ 0) (hgram : H * H.transpose = 0)
    (hsym : H + H.transpose = c • 1) : 2 * H.rank = Fintype.card ι := by
  classical
  have upper := Matrix.rank_add_rank_le_card_of_mul_eq_zero hgram
  rw [Matrix.rank_transpose] at upper
  have inside : LinearMap.ker H.mulVecLin ≤ LinearMap.range H.transpose.mulVecLin := by
    intro x hx
    have zero : H *ᵥ x = 0 := hx
    have h := congrArg (fun M : Matrix ι ι F => M *ᵥ x) hsym
    simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, zero, zero_add] at h
    refine ⟨c⁻¹ • x, ?_⟩
    rw [map_smul]
    change c⁻¹ • (H.transpose *ᵥ x) = x
    rw [h, inv_smul_smul₀ hc]
  have lower := Submodule.finrank_mono inside
  change Module.finrank F (LinearMap.ker H.mulVecLin) ≤ H.transpose.rank at lower
  rw [Matrix.rank_transpose] at lower
  have dim := H.mulVecLin.finrank_range_add_finrank_ker
  rw [Module.finrank_pi] at dim
  change H.rank + _ = _ at dim
  omega

private theorem half {a b : ℕ} (h : 2*a=b) : a=b/2 := by omega

private theorem field_half {F : Type*} [Field F] {n : ℕ} (H : Matrix (Fin n) (Fin n) F)
    {c : F} (hc : c ≠ 0) (hgram : H * H.transpose = 0)
    (hsym : H + H.transpose = c • 1) : H.rank = n/2 :=
  @half H.rank n ((twice_rank H hc hgram hsym).trans (Fintype.card_fin n))

/-- Apply the rank identity after reducing modulo three. -/
theorem rank_mod_three {F : Type*} [Field F] [CharP F 3] {n : ℕ}
    (H : Matrix (Fin n) (Fin n) F) (hgram : H * H.transpose = 0)
    (hsym : H + H.transpose = (2 : F) • 1) : H.rank = n/2 := by
  have hc : (2 : F) ≠ 0 := by
    intro hz
    have hv : 3 ∣ 2 := (CharP.cast_eq_zero_iff F 3 2).mp (by simpa using hz)
    exact (by decide : ¬ 3 ∣ 2) hv
  exact field_half H hc hgram hsym

/-- The integral skew and Gram identities determine the rank after reduction
to any field of characteristic three. -/
theorem integer_skew_rank (F : Type*) [Field F] [CharP F 3] {n : ℕ}
    (hn : 3 ∣ n) (H : Matrix (Fin n) (Fin n) ℤ)
    (hgram : H * H.transpose = n • 1) (hsym : H + H.transpose = (2 : ℕ) • 1) :
    (H.map (Int.cast : ℤ → F)).rank = n/2 := by
  let f : Matrix (Fin n) (Fin n) ℤ →+* Matrix (Fin n) (Fin n) F :=
    (Int.castRingHom F).mapMatrix
  have ht : (f H).transpose = f H.transpose := rfl
  have hz : (n : F) = 0 := (CharP.cast_eq_zero_iff F 3 n).mpr hn
  change (f H).rank = _
  apply rank_mod_three
  · rw [ht, ← map_mul, hgram, map_nsmul, map_one, ← Nat.cast_smul_eq_nsmul F, hz, zero_smul]
  · rw [ht, ← map_add, hsym, map_nsmul, map_one]
    exact (Nat.cast_smul_eq_nsmul F 2 (1 : Matrix (Fin n) (Fin n) F)).symm

/-- The skew comparison in the construction manuscript, including passage
from its integer identities to characteristic three. -/
theorem skew_885924 (F : Type*) [Field F] [CharP F 3]
    (H : Matrix (Fin 885924) (Fin 885924) ℤ)
    (hgram : H * H.transpose = (885924 : ℕ) • 1)
    (hsym : H + H.transpose = (2 : ℕ) • 1) :
    (H.map (Int.cast : ℤ → F)).rank = 442962 :=
  integer_skew_rank F (by decide : 3 ∣ 885924) H hgram hsym

end ButsonTowers.SkewRank
