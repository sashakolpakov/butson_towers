import ButsonTowers.ReflectionConvention
import ButsonTowers.GoethalsSeidel
import ButsonTowers.Data.T631
import Mathlib.LinearAlgebra.Matrix.Reindex

namespace ButsonTowers.UnrealRank
open GoethalsSeidel
open scoped BigOperators

abbrev FrameIndex := Fin 4 × ZMod 631

/-- Multiply the T-source column by the printed skew matrix Δ. -/
def deltaColumn {R : Type*} [Ring R] (b : Fin 4 → R) : Fin 4 → R :=
  ![b 1+b 2+b 3, -b 0+b 2-b 3, -b 0-b 1+b 3, -b 0+b 1-b 2]

private theorem delta_dot (u v : Fin 4 → ℤ) :
    (∑ i, deltaColumn u i * deltaColumn v i) = 3*∑ i, u i*v i := by
  simp [deltaColumn, Fin.sum_univ_succ]
  ring

def deltaRows (i : Fin 4) (x : ZMod 631) : ℤ := deltaColumn (fun j => Data.t631Int j x) i

private theorem delta_corr (s : ZMod 631) :
    (∑ i, ∑ x, deltaRows i x * deltaRows i (x+s)) = if s=0 then (1893:ℤ) else 0 := by
  rw [Finset.sum_comm]
  simp only [deltaRows, delta_dot, ← Finset.mul_sum]
  rw [Finset.sum_comm, Data.t631_int_corr]
  split <;> norm_num

/-- Literal integral Goethals–Seidel array with the reversal i+j=−1
used by the archived matrix program. -/
def intArray (a : Fin 4 → ZMod 631 → ℤ) : Matrix FrameIndex FrameIndex ℤ := fun u v =>
  (if entrySign u.1 v.1 = 1 then 1 else -1) *
    a (channel u.1 v.1) (entryArgumentAt (-1) u.1 v.1 u.2 v.2)

private theorem intArray_cast (a : Fin 4 → ZMod 631 → ℤ) :
    (intArray a).map (Int.cast : ℤ → ℚ) = gsAt (-1) (fun i x => (a i x : ℚ)) := by
  ext ⟨i,x⟩ ⟨j,y⟩
  rw [gsAt_apply]
  rcases entrySign_sign i j with h | h <;> norm_num [intArray, h]

/-- U = GS(Δb) in the manuscript's frame P=U−V, Q=U+V. -/
def frameU : Matrix FrameIndex FrameIndex ℤ := intArray deltaRows

/-- V = GS(b), using exactly the same source and reversal. -/
def frameV : Matrix FrameIndex FrameIndex ℤ := intArray Data.t631Int

private theorem intArray_gram (rows : Fin 4 → ZMod 631 → ℤ) (w : ℕ)
    (hw : ∀ s, (∑ i, ∑ x, rows i x * rows i (x+s)) = if s=0 then (w:ℤ) else 0) :
    intArray rows * (intArray rows).transpose = w • 1 := by
  let a := fun i x => (rows i x : ℚ)
  have corr (s : ZMod 631) :
      (∑ i, ∑ x, a i x*a i (x+s)) = if s=0 then (w:ℚ) else 0 := by
    dsimp only [a]
    exact_mod_cast hw s
  have hh := gs_gram a w (GroupAlgebra.sum_regular_gram a w corr)
  let e := (translationIndex (316 : ZMod 631)).symm
  let g := Matrix.reindexAlgEquiv ℚ ℚ e
  have ht : (g (gs a)).transpose = g (gs a).transpose := rfl
  have hcast : (intArray rows).map (Int.cast : ℤ → ℚ) = g (gs a) :=
    (intArray_cast _).trans (python_reflection_631 a)
  let f : Matrix FrameIndex FrameIndex ℤ →+* Matrix FrameIndex FrameIndex ℚ :=
    (Int.castRingHom ℚ).mapMatrix
  have injective : Function.Injective f := by
    intro A B h
    ext i j
    exact Int.cast_injective (congrArg (fun M : Matrix FrameIndex FrameIndex ℚ => M i j) h)
  apply injective
  rw [map_mul, map_nsmul, map_one]
  change (intArray rows).map (Int.cast : ℤ → ℚ) * ((intArray rows).map (Int.cast : ℤ → ℚ)).transpose = _
  rw [hcast, ht, ← map_mul, hh, map_smul, map_one]
  exact Nat.cast_smul_eq_nsmul ℚ w _

theorem frameU_gram : frameU * frameU.transpose = (1893 : ℕ) • 1 :=
  intArray_gram deltaRows 1893 delta_corr

theorem frameV_gram : frameV * frameV.transpose = (631 : ℕ) • 1 :=
  intArray_gram Data.t631Int 631 Data.t631_int_corr

private theorem sum_dot (u v : Fin 4 → ℤ) :
    (∑ i, (deltaColumn u i+u i)*(deltaColumn v i+v i)) = 4*∑ i, u i*v i := by
  simp [deltaColumn, Fin.sum_univ_succ]
  ring

theorem frame_sum_gram : (frameU+frameV) * (frameU+frameV).transpose = (2524 : ℕ) • 1 := by
  have corr (s : ZMod 631) :
      (∑ i, ∑ x, (deltaRows i x+Data.t631Int i x)*(deltaRows i (x+s)+Data.t631Int i (x+s))) =
        if s=0 then (2524:ℤ) else 0 := by
    rw [Finset.sum_comm]
    simp only [deltaRows, sum_dot, ← Finset.mul_sum]
    rw [Finset.sum_comm, Data.t631_int_corr]
    split <;> norm_num
  have eq : frameU+frameV = intArray (fun i x => deltaRows i x+Data.t631Int i x) := by
    ext i j
    simp [frameU, frameV, intArray, mul_add]
  rw [eq]
  exact intArray_gram _ 2524 corr

theorem frame_cross : frameU*frameV.transpose + frameV*frameU.transpose = 0 := by
  calc
    _ = (frameU+frameV)*(frameU+frameV).transpose -
        frameU*frameU.transpose - frameV*frameV.transpose := by
      rw [Matrix.transpose_add, add_mul, mul_add, mul_add]; abel
    _ = 0 := by rw [frame_sum_gram, frameU_gram, frameV_gram]; abel

theorem frameU_gram_mod_three :
    let Y := frameU.map (Int.cast : ℤ → ZMod 3)
    Y * Y.transpose = 0 := by
  let f : Matrix FrameIndex FrameIndex ℤ →+* Matrix FrameIndex FrameIndex (ZMod 3) :=
    (Int.castRingHom (ZMod 3)).mapMatrix
  change f frameU * f frameU.transpose = 0
  rw [← map_mul, frameU_gram, map_nsmul, map_one, ← Nat.cast_smul_eq_nsmul (ZMod 3)]
  rw [(ZMod.natCast_eq_zero_iff 1893 3).mpr (by decide), zero_smul]

theorem frameV_gram_mod_three :
    let V := frameV.map (Int.cast : ℤ → ZMod 3)
    V * V.transpose = 1 := by
  let f : Matrix FrameIndex FrameIndex ℤ →+* Matrix FrameIndex FrameIndex (ZMod 3) :=
    (Int.castRingHom (ZMod 3)).mapMatrix
  change f frameV * f frameV.transpose = 1
  rw [← map_mul, frameV_gram, map_nsmul, map_one, ← Nat.cast_smul_eq_nsmul (ZMod 3)]
  have one : ((631:ℕ):ZMod 3)=1 := by decide +kernel
  rw [one, one_smul]

theorem frame_cross_mod_three :
    let U := frameU.map (Int.cast : ℤ → ZMod 3)
    let V := frameV.map (Int.cast : ℤ → ZMod 3)
    U * V.transpose + V * U.transpose = 0 := by
  let f : Matrix FrameIndex FrameIndex ℤ →+* Matrix FrameIndex FrameIndex (ZMod 3) :=
    (Int.castRingHom (ZMod 3)).mapMatrix
  change f frameU * f frameV.transpose + f frameV * f frameU.transpose = 0
  rw [← map_mul, ← map_mul, ← map_add, frame_cross, map_zero]

end ButsonTowers.UnrealRank
