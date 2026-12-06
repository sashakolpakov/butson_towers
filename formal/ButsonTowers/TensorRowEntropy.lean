import ButsonTowers.TensorSectionClasses
import ButsonTowers.TensorRowAsymptotics
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

namespace ButsonTowers.TensorSectionSwitches
open Filter Topology

noncomputable def quarterWidth (n : ℕ) : ℕ := ⌊(n:ℝ)^(1/4:ℝ)⌋₊

theorem quarterWidth_le (n : ℕ) (hn : 1≤n) : quarterWidth n≤n := by
  apply Nat.floor_le_of_le
  nth_rw 2 [←Real.rpow_one (n:ℝ)]
  exact Real.rpow_le_rpow_of_exponent_le (by exact_mod_cast hn) (by norm_num)

theorem switched_classes_upper {R : Type*} [Ring R] {n s : ℕ} [NeZero n]
    (D : Matrix (ZMod n) (ZMod n) R) : switchClassCount D s≤2^(n*s) := by
  classical
  let T := switchSetoid D s
  have h := Nat.card_le_card_of_surjective (Quotient.mk T) Quotient.mk_surjective
  simpa [switchClassCount,T,Nat.card_eq_fintype_card,Choices,ZMod.card,←pow_mul,Nat.mul_comm] using h

private theorem quarter_log_bounds {n : ℕ} [NeZero n] (D : Matrix (ZMod n) (ZMod n) ℝ)
    (sign : ∀i j,D i j=1 ∨ D i j= -1) :
    let x := (n:ℝ)
    let q := x^(1/4:ℝ)
    let K := switchClassCount D (quarterWidth n)
    1 - (2*Real.log 2+2*Real.log (2*x))/(q*Real.log 2) ≤ Real.log K/(x^(5/4:ℝ)*Real.log 2) ∧
      Real.log K/(x^(5/4:ℝ)*Real.log 2) ≤ 1 := by
  have hn := NeZero.pos n
  have xone : 1≤(n:ℝ) := by exact_mod_cast hn
  have xp : 0<(n:ℝ) := by positivity
  let q := (n:ℝ)^(1/4:ℝ)
  let s := quarterWidth n
  let K := switchClassCount D s
  let L := Real.log 2
  have lp : 0<L := Real.log_pos (by norm_num)
  have qp : 0<q := Real.rpow_pos_of_pos xp _
  have dim : (n:ℝ)^(5/4:ℝ)=(n:ℝ)*q := by
    rw [show (5/4:ℝ)=1+1/4 by norm_num,Real.rpow_add xp,Real.rpow_one]
  change 1-(2*L+2*Real.log (2*(n:ℝ)))/(q*L) ≤ Real.log K/((n:ℝ)^(5/4:ℝ)*L) ∧ _
  rw [dim]
  have floorlo : q-1≤(s:ℝ) := by
    change q-1≤(⌊q⌋₊:ℝ)
    linarith [Nat.lt_floor_add_one q]
  have floorhi : (s:ℝ)≤q := Nat.floor_le qp.le
  have hs := quarterWidth_le n hn
  have basis := switched_classes_log_lower D hs sign
  change (n:ℝ)*s*L-L-2*n*Real.log (2*(n:ℝ))≤Real.log K at basis
  have seed := switched_classes_lower D hs sign
  have positiveK : 0<K := by
    by_contra! hz
    have e : switchClassCount D s=0 := Nat.eq_zero_of_le_zero hz
    rw [e,zero_mul] at seed
    exact (not_le_of_gt (by positivity : 0<2^(n*s))) seed
  constructor
  · apply (le_div_iff₀ (by positivity)).2
    have ident : (1-(2*L+2*Real.log (2*(n:ℝ)))/(q*L))*((n:ℝ)*q*L)=
        (n:ℝ)*(q-1)*L-(n:ℝ)*L-2*n*Real.log (2*(n:ℝ)) := by
      field_simp; ring
    rw [ident]
    nlinarith only [basis,mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left floorlo xp.le) lp.le,
      mul_le_mul_of_nonneg_right xone lp.le]
  · apply (div_le_iff₀ (by positivity)).2
    have bound : (K:ℝ)≤(2:ℝ)^(n*s) := by exact_mod_cast switched_classes_upper D (s:=s)
    have logBound := Real.log_le_log (by exact_mod_cast positiveK) bound
    rw [Real.log_pow,Nat.cast_mul] at logBound
    exact logBound.trans (by rw [one_mul]; gcongr)

private theorem width_tendsto : Tendsto (fun k : ℕ => ((k+1:ℕ):ℝ)) atTop atTop :=
  tendsto_natCast_atTop_atTop.comp (tendsto_add_atTop_nat 1)

theorem quarterWidth_over_sqrt :
    Tendsto (fun k : ℕ => (quarterWidth (k+1):ℝ)/Real.sqrt ((k+1:ℕ):ℝ)) atTop (𝓝 0) := by
  have up := (tendsto_rpow_neg_atTop (by norm_num : 0<(1/4:ℝ))).comp width_tendsto
  apply squeeze_zero' _ _ up
  · exact Filter.Eventually.of_forall fun k => by positivity
  · apply Filter.Eventually.of_forall
    intro k
    let x := ((k+1:ℕ):ℝ)
    have pos : 0<x := by dsimp [x]; positivity
    change (quarterWidth (k+1):ℝ)/Real.sqrt x≤x^(-(1/4:ℝ))
    calc
      _ ≤ x^(1/4:ℝ)/Real.sqrt x := div_le_div_of_nonneg_right (Nat.floor_le (Real.rpow_nonneg pos.le _)) (Real.sqrt_nonneg _)
      _ = _ := by rw [Real.sqrt_eq_rpow,←Real.rpow_sub pos]; norm_num

/-- The logarithm of the number of represented signed-permutation/transpose
classes is (log 2 + o(1)) n^(5/4), for every sequence of real sign donors. -/
theorem quarter_class_entropy
    (D : (k : ℕ) → Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ)
    (sign : ∀k i j, D k i j=1 ∨ D k i j= -1) :
    Tendsto (fun k : ℕ =>
      Real.log (switchClassCount (D k) (quarterWidth (k+1))) /
        (((k+1:ℕ):ℝ)^(5/4:ℝ)*Real.log 2)) atTop (𝓝 1) := by
  let x (k : ℕ) := ((k+1:ℕ):ℝ)
  have xp (k : ℕ) : 0<x k := by dsimp [x]; positivity
  have qtop := (tendsto_rpow_atTop (by norm_num : 0<(1/4:ℝ))).comp width_tendsto
  have invq : Tendsto (fun k => (x k^(1/4:ℝ))⁻¹) atTop (𝓝 0) :=
    tendsto_inv_atTop_zero.comp qtop
  have logq : Tendsto (fun k => Real.log (x k)/(x k^(1/4:ℝ))) atTop (𝓝 0) :=
    (isLittleO_log_rpow_atTop (by norm_num : 0<(1/4:ℝ))).tendsto_div_nhds_zero.comp width_tendsto
  have decay : Tendsto (fun k => (2*Real.log 2+2*Real.log (2*x k))/(x k^(1/4:ℝ)*Real.log 2))
      atTop (𝓝 0) := by
    have intermediate := ((invq.const_mul (4*Real.log 2)).add (logq.const_mul 2)).div_const (Real.log 2)
    apply (show Tendsto _ _ (𝓝 (0:ℝ)) from by simpa using intermediate).congr'
    apply Filter.Eventually.of_forall
    intro k
    dsimp only
    rw [Real.log_mul (by norm_num : (2:ℝ)≠0) (xp k).ne']
    simp only [one_div]
    ring
  have low := (tendsto_const_nhds (x:=(1:ℝ))).sub decay
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' (by simpa using low) tendsto_const_nhds
  · exact Filter.Eventually.of_forall fun k => by simpa only [x,one_div] using (quarter_log_bounds (D k) (sign k)).1
  · exact Filter.Eventually.of_forall fun k => (quarter_log_bounds (D k) (sign k)).2

/-- One choice of quarter-width diagonals gives both uniform asymptotic
isometry and the sharp leading entropy for an all-width sign donor family. -/
theorem quarter_sections
    (D : (k : ℕ) → Matrix (ZMod (k+1)) (ZMod (k+1)) ℝ) (δ : ℕ → ℝ)
    (sign : ∀ k, TensorSectionNorm.SignEntries (D k))
    (donor : ∀ᶠ k in atTop, TensorRowSections.NearGain (D k) (δ k))
    (hd : Tendsto δ atTop (𝓝 0)) :
    (∃ ε : ℕ → ℝ, Tendsto ε atTop (𝓝 0) ∧
      ∀ᶠ k in atTop, ∀ v : Choices (k+1) (quarterWidth (k+1)),
        TensorRowSections.NearGain (switched (D k) v) (ε k)) ∧
    Tendsto (fun k : ℕ =>
      Real.log (switchClassCount (D k) (quarterWidth (k+1))) /
        (((k+1:ℕ):ℝ)^(5/4:ℝ)*Real.log 2)) atTop (𝓝 1) :=
  ⟨TensorRowSections.uniform_row_sections D (fun k => quarterWidth (k+1)) δ
      sign donor hd quarterWidth_over_sqrt,quarter_class_entropy D sign⟩

end ButsonTowers.TensorSectionSwitches
