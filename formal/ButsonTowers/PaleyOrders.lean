import ButsonTowers.QuadraticPaley
import ButsonTowers.Existence
import Mathlib.Tactic

/-! A conference matrix over every odd finite field and its real Hadamard double. -/
namespace ButsonTowers.PaleyOrders

variable {F : Type} [Field F] [Fintype F] [DecidableEq F]

theorem translated_sum (x : F) : ∑ y : F, quadraticChar F (y-x) = ∑ y : F, quadraticChar F y :=
  (Equiv.subRight x).sum_comp (quadraticChar F)

theorem translated_correlation (hc : ringChar F ≠ 2) (x z : F) :
    ∑ y : F, quadraticChar F (y-x) * quadraticChar F (y-z) =
      (if x=z then (Fintype.card F : ℤ) else 0)-1 := by
  have shift : (∑ y : F, quadraticChar F (y-x) * quadraticChar F (y-z)) =
      ∑ t : F, quadraticChar F t * quadraticChar F (t+(x-z)) := by
    apply Fintype.sum_equiv (Equiv.subRight x)
    intro y
    change _ = quadraticChar F (y-x) * quadraticChar F (y-x+(x-z))
    rw [show y-x+(x-z)=y-z by ring]
  rw [shift]
  split_ifs with he
  · subst z
    simp only [sub_self, add_zero]
    have sq (y : F) : quadraticChar F y * quadraticChar F y =
        1 - (if y=0 then (1:ℤ) else 0) := by
      by_cases h : y=0
      · simp [h]
      · simpa [h, pow_two] using quadraticChar_sq_one h
    simp only [sq, Finset.sum_sub_distrib]
    simp
  · simpa using quadraticChar_off_correlation F hc (x-z) (sub_ne_zero.mpr he)

def conference : Matrix (Option F) (Option F) ℚ
  | none, none => 0
  | none, some _ => 1
  | some _, none => 1
  | some x, some y => (quadraticChar F (y-x) : ℚ)

theorem conference_gram (hc : ringChar F ≠ 2) :
    (conference : Matrix (Option F) (Option F) ℚ) * conference.transpose =
      (Fintype.card F : ℚ) • 1 := by
  ext i j
  cases i with
  | none =>
    cases j with
    | none => simp [Matrix.mul_apply, Matrix.transpose_apply, Fintype.sum_option, conference]
    | some z =>
      have hz := (translated_sum z).trans (quadraticChar_sum_zero hc)
      simpa [Matrix.mul_apply, Matrix.transpose_apply, Fintype.sum_option, conference]
        using (show (∑ y : F, (quadraticChar F (y-z) : ℚ)) = 0 by exact_mod_cast hz)
  | some x =>
    cases j with
    | none =>
      have hx := (translated_sum x).trans (quadraticChar_sum_zero hc)
      simpa [Matrix.mul_apply, Matrix.transpose_apply, Fintype.sum_option, conference]
        using (show (∑ y : F, (quadraticChar F (y-x) : ℚ)) = 0 by exact_mod_cast hx)
    | some z =>
      have h : (∑ y : F, (quadraticChar F (y-x) : ℚ) * (quadraticChar F (y-z) : ℚ)) =
          (if x=z then (Fintype.card F : ℚ) else 0)-1 := by
        exact_mod_cast translated_correlation hc x z
      simp only [Matrix.mul_apply, Matrix.transpose_apply, Fintype.sum_option, conference,
        Matrix.smul_apply, Matrix.one_apply, Option.some.injEq, smul_eq_mul, mul_ite,
        mul_one, mul_zero, h]
      ring

theorem conference_hadamard (hc : ringChar F ≠ 2) : HadamardExists (2*(Fintype.card F+1)) := by
  let C : Matrix (Option F) (Option F) ℚ := conference
  let q : ℚ := Fintype.card F
  have hq : q ≠ 0 := by dsimp [q]; positivity
  have gram : C*C.transpose=q • 1 := conference_gram hc
  have invgram : C*(q⁻¹ • C.transpose) = 1 := by
    rw [Matrix.mul_smul, gram, smul_smul, inv_mul_cancel₀ hq, one_smul]
  have flip := mul_eq_one_comm.mp invgram
  rw [Matrix.smul_mul] at flip
  have gram' : C.transpose*C=q • 1 := by
    simpa [smul_smul, hq] using congrArg (fun M : Matrix (Option F) (Option F) ℚ => q • M) flip
  have diag (i : Option F) : C i i=0 := by cases i <;> simp [C,conference]
  have off (i j : Option F) (hne : i≠j) : C i j=1 ∨ C i j= -1 := by
    cases i with
    | none => cases j <;> simp_all [C,conference]
    | some x =>
      cases j with
      | none => simp [C,conference]
      | some y =>
        have hxy : y≠x := fun he => hne (congrArg some he.symm)
        change ((quadraticChar F (y-x) : ℤ) : ℚ) = 1 ∨
          ((quadraticChar F (y-x) : ℤ) : ℚ) = -1
        exact_mod_cast quadraticChar_dichotomy (sub_ne_zero.mpr hxy)
  have signs : IsSignMatrix (C+1) ∧ IsSignMatrix (C-1) := by
    constructor <;> intro x y <;> by_cases h : x=y
    · simp [h,Matrix.add_apply,diag]
    · simpa [Matrix.add_apply, Matrix.one_apply, h] using off x y h
    · simp [h,Matrix.sub_apply,diag]
    · simpa [Matrix.sub_apply, Matrix.one_apply, h] using off x y h
  let H := Matrix.fromBlocks (C+1) (C-1) (C.transpose-1) (-(C.transpose+1))
  apply hadamard_exists_of_card H
  · refine ⟨Fintype.card_pos, ?_, ?_⟩
    · have hs := signs
      rintro (i|i) (j|j)
      · exact hs.1 i j
      · exact hs.2 i j
      · change (C.transpose-1) i j=1 ∨ (C.transpose-1) i j= -1
        rw [show C.transpose-1=(C-1).transpose by simp, Matrix.transpose_apply]
        exact hs.2 j i
      · change -(C.transpose+1) i j=1 ∨ -(C.transpose+1) i j= -1
        rw [show C.transpose+1=(C+1).transpose by simp, Matrix.transpose_apply]
        rcases hs.1 j i with hh|hh <;> simp [hh]
    · dsimp only [H]
      rw [Matrix.fromBlocks_transpose, Matrix.fromBlocks_multiply, ← Matrix.fromBlocks_one,
          Matrix.fromBlocks_smul]
      simp only [Matrix.transpose_add, Matrix.transpose_sub, Matrix.transpose_one,
        Matrix.transpose_neg, Matrix.transpose_transpose, add_mul, mul_add, sub_mul, mul_sub,
        one_mul, mul_one, neg_mul, mul_neg, gram, gram', smul_zero,
        Fintype.card_sum, Fintype.card_option, Nat.cast_add, Nat.cast_one]
      dsimp only [q]
      congr 1 <;> module
  · simp; omega

theorem odd_prime {p : ℕ} (hp : p.Prime) (hodd : p≠2) : HadamardExists (2*(p+1)) := by
  letI : Fact p.Prime := ⟨hp⟩
  have hc : ringChar (ZMod p) ≠ 2 := by rwa [ringChar.eq (ZMod p) p]
  simpa using conference_hadamard (F:=ZMod p) hc

end ButsonTowers.PaleyOrders
