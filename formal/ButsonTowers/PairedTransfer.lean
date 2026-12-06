import ButsonTowers.ScalarFrame
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Tactic.NormNum

/-! The paired core in Kline's transfer. The two sides of the input matrix
need not commute with blockwise multiplication by the order-two Hadamard. -/

namespace ButsonTowers.PairedTransfer

open scoped Kronecker BigOperators

def hTwo : Matrix (Fin 2) (Fin 2) ℚ := !![1,1;1,-1]

theorem hTwo_square : hTwo * hTwo = (2 : ℚ) • (1 : Matrix (Fin 2) (Fin 2) ℚ) := by
  ext i j
  fin_cases i <;> fin_cases j <;> norm_num [hTwo, Matrix.mul_apply, Fin.sum_univ_two]

theorem hTwo_symm : hTwo.transpose = hTwo := by decide +kernel

variable {K : Type*} [Fintype K] [DecidableEq K]

def tileDiagonal : Matrix (K × Fin 2) (K × Fin 2) ℚ :=
  (1 : Matrix K K ℚ) ⊗ₖ hTwo

omit [Fintype K] in
theorem tileDiagonal_symm : (tileDiagonal (K:=K)).transpose = tileDiagonal := by
  change (1 : Matrix K K ℚ).transpose ⊗ₖ hTwo.transpose = _
  simp [hTwo_symm,tileDiagonal]

theorem tileDiagonal_square : tileDiagonal (K:=K) * tileDiagonal = (2 : ℚ) • 1 := by
  unfold tileDiagonal
  rw [← Matrix.mul_kronecker_mul, one_mul, hTwo_square, Matrix.kronecker_smul,
    Matrix.one_kronecker_one]

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def opposite (D F : Matrix ι ι ℚ) : Matrix ι ι ℚ :=
  (-1/2 : ℚ) • (D * F * D).transpose

def linked (D F : Matrix ι ι ℚ) : Matrix (ι ⊕ ι) (ι ⊕ ι) ℚ :=
  Matrix.fromBlocks D F (opposite D F) D

theorem transpose_gram (F : Matrix ι ι ℚ) (b : ℚ) (hb : b ≠ 0)
    (hg : F * F.transpose = b • 1) : F.transpose * F = b • 1 := by
  have h : F * (b⁻¹ • F.transpose) = 1 := by
    rw [Matrix.mul_smul, hg, smul_smul, inv_mul_cancel₀ hb, one_smul]
  have ht := mul_eq_one_comm.mp h
  have ht' := congrArg (fun M : Matrix ι ι ℚ => b • M) ht
  simpa [Matrix.smul_mul, smul_smul, hb] using ht'

theorem linked_gram (D F : Matrix ι ι ℚ) (b : ℚ)
    (hD : D.transpose=D) (hD2 : D*D=(2:ℚ) • 1)
    (hF : F*F.transpose=b • 1) (hFt : F.transpose*F=b • 1) :
    linked D F * (linked D F).transpose = (b+2) • 1 := by
  let G := opposite D F
  have hG : G = (-1/2 : ℚ) • (D * F.transpose * D) := by
    simp [G, opposite, Matrix.transpose_mul, hD, Matrix.mul_assoc]
  have hGt : G.transpose = (-1/2 : ℚ) • (D * F * D) := by
    simp [G, opposite, Matrix.transpose_smul]
  have hcross : D * G.transpose + F * D = 0 := by
    rw [hGt, Matrix.mul_smul, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hD2,
      Matrix.smul_mul, Matrix.smul_mul, one_mul, smul_smul]
    norm_num
  have hcross' : G * D + D * F.transpose = 0 := by
    have ht := congrArg Matrix.transpose hcross
    simpa [Matrix.transpose_add, Matrix.transpose_mul, hD] using ht
  have hGG : G * G.transpose = b • 1 := by
    rw [hGt,hG,Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    have regroup : (D * F.transpose * D) * (D * F * D) =
        D * (F.transpose * (D * D) * F) * D := by noncomm_ring
    rw [regroup, hD2, Matrix.mul_smul, mul_one, Matrix.smul_mul, hFt,
      Matrix.mul_smul, Matrix.mul_smul, mul_one, Matrix.smul_mul, Matrix.smul_mul,
      hD2, smul_smul, smul_smul, smul_smul]
    congr 1
    ring
  change Matrix.fromBlocks D F G D * (Matrix.fromBlocks D F G D).transpose = _
  rw [Matrix.fromBlocks_transpose, Matrix.fromBlocks_multiply, hD, hD2, hF, hGG,
    hcross, hcross', ← add_smul, ← add_smul, add_comm (2 : ℚ) b,
    ← Matrix.fromBlocks_one (l:=ι) (m:=ι), Matrix.fromBlocks_smul, smul_zero]

private def sg (b : Bool) : ℚ := if b then -1 else 1

private theorem transformed_tile_sign : ∀ a b c d : Bool,
    sg a * sg b * sg c * sg d = -1 →
    IsSignMatrix (opposite hTwo (!![sg a,sg b;sg c,sg d])) := by
  unfold IsSignMatrix
  decide +kernel

theorem opposite_tile_sign (F : Matrix (K × Fin 2) (K × Fin 2) ℚ)
    (hf : IsSignMatrix F) (hp : ∀ r c : K, F (r,0) (c,0)*F (r,0) (c,1)*
      F (r,1) (c,0)*F (r,1) (c,1) = -1) :
    IsSignMatrix (opposite tileDiagonal F) := by
  intro ⟨r,e⟩ ⟨c,f⟩
  let T : Matrix (Fin 2) (Fin 2) ℚ := fun i j => F (c,i) (r,j)
  have localEntry : opposite tileDiagonal F (r,e) (c,f) = opposite hTwo T e f := by
    simp only [opposite, Matrix.smul_apply, Matrix.transpose_apply, Matrix.mul_apply,
      Fintype.sum_prod_type, tileDiagonal, Matrix.kronecker_apply, Matrix.one_apply]
    simp [T, ite_mul, mul_ite]
  rw [localEntry]
  have abit (i j : Fin 2) : ∃ b, T i j = sg b := by
    rcases hf (c,i) (r,j) with h|h
    · exact ⟨false,h⟩
    · exact ⟨true,h⟩
  obtain ⟨a,ha⟩ := abit 0 0
  obtain ⟨b,hb⟩ := abit 0 1
  obtain ⟨d,hd⟩ := abit 1 0
  obtain ⟨g,hg⟩ := abit 1 1
  have eqT : T = !![sg a,sg b;sg d,sg g] := by
    ext i j
    fin_cases i <;> fin_cases j
    exacts [ha,hb,hd,hg]
  rw [eqT]
  apply transformed_tile_sign a b d g _ e f
  rw [←ha,←hb,←hd,←hg]
  exact hp c r

end ButsonTowers.PairedTransfer
