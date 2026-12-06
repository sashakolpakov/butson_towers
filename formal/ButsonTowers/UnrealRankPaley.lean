import ButsonTowers.UnrealSavedHadamard
import ButsonTowers.UnrealRankExact
import ButsonTowers.PaleyOrders
import Mathlib.Tactic.NormNum.Prime

/-! The two integral seeds at the common order 885924, on the same finite
index type. Negating the finite rows of the skew Paley representative gives
the normalized border and the character core minus the identity. -/

namespace ButsonTowers.UnrealRank

private abbrev p := 885923
private instance primeOrder : Fact (Nat.Prime p) := ⟨by norm_num [p]⟩
private abbrev K := ZMod p
private abbrev IX := Option K
private abbrev H := Matrix IX IX ℤ
private abbrev R := Matrix IX IX ℚ
private def rowSign : IX → ℚ | none => 1 | some _ => -1

private noncomputable def skewConf : H
  | none, none => 0
  | none, some _ => 1
  | some _, none => -1
  | some x, some y => -quadraticChar K (y-x)

private noncomputable abbrev confQ : R := skewConf.map (Int.cast : ℤ → ℚ)

private theorem char_reverse (x y : K) : quadraticChar K (x-y) = -quadraticChar K (y-x) := by
  have hmod : Fintype.card K % 4 = 3 := by rw [ZMod.card]; decide
  have minus : quadraticChar K (-1) = -1 :=
    quadraticChar_neg_one_iff_not_isSquare.mpr (by simpa [FiniteField.isSquare_neg_one_iff] using hmod)
  rw [show x-y=(-1)*(y-x) by ring,map_mul,minus,neg_one_mul]

private theorem skewConf_skew : skewConf.transpose = -skewConf := by
  ext x y
  cases x with
  | none => cases y <;> simp [skewConf]
  | some x => cases y with
    | none => simp [skewConf]
    | some y => simp [skewConf,char_reverse x y]

private theorem conf_gram : confQ*confQ.transpose = (p:ℚ) • 1 := by
  let D : R := Matrix.diagonal rowSign
  let C : R := PaleyOrders.conference
  have eq : confQ=D*C := by
    ext x y
    cases x <;> cases y <;> simp [D,C,Matrix.diagonal_mul,rowSign,PaleyOrders.conference,skewConf]
  have dt : D.transpose=D := Matrix.diagonal_transpose _
  have dd : D*D=1 := by
    rw [show D*D=Matrix.diagonal (fun i => rowSign i*rowSign i) from Matrix.diagonal_mul_diagonal _ _]
    have ss : (fun i => rowSign i*rowSign i) = fun _ : IX => (1:ℚ) := by
      funext i; cases i <;> simp [rowSign]
    rw [ss,Matrix.diagonal_one]
  have hc : ringChar K ≠2 := by rw [ringChar.eq K p]; decide
  have cg : C*C.transpose=(p:ℚ) • 1 := by simpa [C,ZMod.card] using PaleyOrders.conference_gram hc
  rw [eq,Matrix.transpose_mul,dt,Matrix.mul_assoc,← Matrix.mul_assoc C,cg,
    Matrix.smul_mul,Matrix.one_mul,Matrix.mul_smul,dd]

private noncomputable def paleyOnField : H := 1+skewConf

private theorem intSkew : paleyOnField + paleyOnField.transpose = (2:ℕ) • 1 := by
  simp only [paleyOnField,Matrix.transpose_add,Matrix.transpose_one,skewConf_skew,two_smul]; abel

private theorem fieldHadamard : IsHadamard (paleyOnField.map (Int.cast : ℤ → ℚ)) := by
  refine ⟨Fintype.card_pos,?_,?_⟩
  · intro i j
    cases i with
    | none => cases j <;> simp [paleyOnField,skewConf]
    | some x => cases j with
      | none => simp [paleyOnField,skewConf]
      | some y =>
        by_cases he : x=y
        · subst y; simp [paleyOnField,skewConf]
        · have hz : y-x≠0 := sub_ne_zero.mpr (Ne.symm he)
          rcases quadraticChar_dichotomy hz with ht|ht <;> simp [paleyOnField,skewConf,he,ht]
  · have hmap : paleyOnField.map (Int.cast : ℤ → ℚ)=1+confQ := by
      let φ : H →+* R := (Int.castRingHom ℚ).mapMatrix
      change φ ((1:H)+skewConf)=1+φ skewConf
      rw [map_add,map_one]
    have st : confQ.transpose= -confQ := by
      change skewConf.transpose.map (Int.cast : ℤ → ℚ)=_
      rw [skewConf_skew]; ext i j; simp
    rw [hmap,Matrix.transpose_add,Matrix.transpose_one,add_mul,mul_add,
      Matrix.one_mul,Matrix.one_mul,mul_add,Matrix.mul_one,conf_gram,st]
    simp only [Fintype.card_option,ZMod.card,Nat.cast_add,Nat.cast_one]
    module

private theorem orderIX : Fintype.card IX=885924 := by simp [IX,K,p,ZMod.card]
private noncomputable def fields := (Fintype.equivFinOfCardEq orderIX).symm
private theorem orderSaved : Fintype.card SavedIndex=885924 := by
  simp [SavedIndex,Index,Axis,Three,FrameIndex,Fintype.card_prod,ZMod.card]
private noncomputable def savedAxesFin := (Fintype.equivFinOfCardEq orderSaved).symm

noncomputable def savedSeed : Matrix (Fin 885924) (Fin 885924) ℤ :=
  savedRepresentative.submatrix savedAxesFin savedAxesFin
noncomputable def paleySeed : Matrix (Fin 885924) (Fin 885924) ℤ :=
  paleyOnField.submatrix fields fields

theorem savedSeed_hadamard : IsHadamard (savedSeed.map (Int.cast : ℤ → ℚ)) :=
  hadamard_reindex _ savedAxesFin saved_isHadamard

theorem paleySeed_hadamard : IsHadamard (paleySeed.map (Int.cast : ℤ → ℚ)) :=
  hadamard_reindex _ fields fieldHadamard

theorem savedSeed_rank : (savedSeed.map (Int.cast : ℤ → F)).rank = 246090 := by
  change ((savedRepresentative.map (Int.cast : ℤ → F)).submatrix savedAxesFin savedAxesFin).rank=_
  rw [Matrix.rank_submatrix,saved_rank_exact]

theorem paleySeed_gram : paleySeed * paleySeed.transpose = (885924:ℕ) • 1 := by
  let φ : Matrix (Fin 885924) (Fin 885924) ℤ →+* Matrix (Fin 885924) (Fin 885924) ℚ :=
    (Int.castRingHom ℚ).mapMatrix
  have inj : Function.Injective φ := by
    intro A B eq; ext x y
    exact Int.cast_injective (congrArg (fun M : Matrix (Fin 885924) (Fin 885924) ℚ => M x y) eq)
  apply inj
  rw [map_mul,map_nsmul,map_one]
  change (paleySeed.map (Int.cast : ℤ → ℚ)) * (paleySeed.map (Int.cast : ℤ → ℚ)).transpose=_
  rw [paleySeed_hadamard.2.2,Fintype.card_fin,Nat.cast_smul_eq_nsmul]

theorem paleySeed_skew : paleySeed + paleySeed.transpose = (2:ℕ) • 1 := by
  ext x y
  have eq := congrArg (fun (M : H) => M (fields x) (fields y)) intSkew
  change paleyOnField (fields x) (fields y) + paleyOnField (fields y) (fields x) = _
  simpa [Matrix.one_apply,Matrix.smul_apply] using eq

theorem paleySeed_rank : (paleySeed.map (Int.cast : ℤ → F)).rank = 442962 :=
  SkewRank.skew_885924 F paleySeed paleySeed_gram paleySeed_skew

end ButsonTowers.UnrealRank
