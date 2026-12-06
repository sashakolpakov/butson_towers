import ButsonTowers.ShortIntervalSymmetricWords
import ButsonTowers.ShortIntervalClifford
import ButsonTowers.ShortIntervalOrders

namespace ButsonTowers.ShortIntervalSymmetric
noncomputable section
open ShortIntervalPacket ShortIntervalBound ShortIntervalLengths
open scoped Kronecker

/-- The columns of the spread packet give complementary binary words. -/
theorem packetWords {q v : ℕ} [NeZero q] (s : Certificate q v) :
    ∃ b : Fin (2^(v+1)) → ZMod q → ℚ, (∀ i t, b i t=1 ∨ b i t= -1) ∧
      ∀ a, (∑ i, ∑ t, b i t*b i (t+a))=
        if a=0 then ((2^(v+1):ℕ):ℚ)*q else 0 := by
  classical
  let I := Fin (2^v) × Fin 2
  let k := 2^(v+1)
  let e : I ≃ Fin k := Fintype.equivFinOfCardEq (by simp [I,k,pow_succ])
  obtain ⟨W,hw⟩ := ShortIntervals.walsh v
  let D := colourBlock W
  let H := fun t => s.taps t*D
  let j : I := (0,0)
  refine ⟨fun i t => H t (e.symm i) j,fun i t => spread_signs _ _ (s.colours t) hw.2.1 _ _,?_⟩
  intro a
  have transport : (∑ t, (H t).transpose * H (t+a)) =
      D.transpose * (∑ t, (s.taps t).transpose * s.taps (t+a)) * D := by
    simp [H,Matrix.transpose_mul,Matrix.mul_sum,Matrix.sum_mul,Matrix.mul_assoc]
  have gram : (∑ t, (H t).transpose * H (t+a)) =
      if a=0 then (((2^(v+1):ℕ):ℚ)*q) • 1 else 0 := by
    rw [transport]
    by_cases ha : a=0
    · subst a
      simp only [add_zero,s.energy,Matrix.mul_smul,Matrix.mul_one,Matrix.smul_mul,ite_true]
      rw [show D.transpose*D=(Fintype.card (Fin (2^v)):ℚ) • 1 from colourBlock_gram W hw,smul_smul]
      simp only [Fintype.card_fin,Nat.cast_pow,Nat.cast_ofNat]
      rw [pow_succ]
      ring_nf
    · simp [ha,periodize s.taps a ha s.lags]
  have entry := congrArg (fun M : Matrix I I ℚ => M j j) gram
  rw [Finset.sum_comm]
  have switch (t : ZMod q) : (∑ i, H t (e.symm i) j * H (t+a) (e.symm i) j) =
      ∑ i, H t i j * H (t+a) i j := Fintype.sum_equiv e.symm _ _ (by simp)
  apply Eq.trans (Finset.sum_congr rfl (fun t _ => switch t))
  by_cases ha : a=0 <;>
    simpa [ha,Matrix.sum_apply,Matrix.mul_apply,Matrix.transpose_apply,Matrix.smul_apply] using entry

/-- A literal packet with k=2^w rows gives a symmetric Hadamard square
at the same odd part, with width exponent w+8k. -/
theorem symmetric_from_packetAt {w q : ℕ} (p : PacketAt w q) :
    SymmetricHadamardExists (2^(w+8*2^w)*q) := by
  classical
  obtain ⟨v,pos,rfl,s,_⟩ := p
  letI := pos
  obtain ⟨b,signs,corr⟩ := packetWords s
  let E := Fin (v+1) → ZMod 2
  let k := 2^(v+1)
  have card : Fintype.card E=k := by simp [E,k]
  let labels : E ≃ Fin k := Fintype.equivFinOfCardEq card
  have neg (x:E) : -x=x := by
    funext i
    exact (show ∀ z : ZMod 2, -z=z by decide +kernel) (x i)
  have r := assemble (fromWords labels neg b signs (by simpa [k] using corr))
    (ShortIntervalClifford.families k)
  rw [Fintype.card_prod,card,ZMod.card] at r
  have dim : 16^(2*k)=(2:ℕ)^(8*k) := by
    rw [show (16:ℕ)=2^4 by decide,←pow_mul]
    congr 1
    omega
  rw [dim] at r
  convert r using 1
  rw [pow_add]
  simp [k,Nat.mul_right_comm]

/-- For every prescribed odd q the packet construction supplies a symmetric
real Hadamard matrix at a dyadic multiple, with an explicit uniform exponent scale. -/
theorem symmetric_dyadic_order_of_odd_part
    {κ n₀ : ℕ} (smooth : ThreeLogSmooth κ n₀) :
    ∃ C : ℕ, ∀ q : ℕ, Odd q → ∃ e ≤ 2^(C*3^logStar (q:ℝ)),
      SymmetricHadamardExists (2^e*q) := by
  obtain ⟨C,h⟩ := packet_widths_from_smooth packetAt_product packetAt_insert
    (threeSmooth_of_primeSmooth (primeSmooth_of_logSmooth smooth))
  refine ⟨C+4,fun q odd => ?_⟩
  obtain ⟨w,hw,p⟩ := h (q:ℝ) (by positivity) q (by simp) odd
  refine ⟨w+8*2^w,?_,symmetric_from_packetAt p⟩
  calc
    w+8*2^w ≤ 2^(w+4) := by
      have h1 := (Nat.lt_two_pow_self (n:=w)).le
      rw [pow_add]
      norm_num
      omega
    _ ≤ _ := by
      apply Nat.pow_le_pow_right (by decide)
      have h1 : 0 < (3:ℕ)^logStar (q:ℝ) := by positivity
      rw [Nat.add_mul]
      omega

theorem symmetric_doubling {n : ℕ} (s : SymmetricHadamardExists n) :
    SymmetricHadamardExists (2*n) := by
  classical
  let T : Matrix (Fin 2) (Fin 2) ℚ := fun i j => if i=1 ∧ j=1 then -1 else 1
  have symT : T.transpose=T := by ext i j; simp [T,Matrix.transpose_apply,and_comm]
  have gramT : T*T.transpose=(2:ℚ) • 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num [T,Matrix.mul_apply,Matrix.transpose_apply,Fin.sum_univ_succ,
        Matrix.smul_apply,Matrix.one_apply]
  obtain ⟨H,⟨pos,signs,gram⟩,sym⟩ := s
  apply symmetric_of_card (T ⊗ₖ H) _ (by rw [←Matrix.kroneckerMap_transpose,symT,sym]) (by simp)
  refine ⟨by simpa using Nat.mul_pos (by decide : 0<2) pos,?_,?_⟩
  · intro i j
    change T i.1 j.1 * H i.2 j.2=1 ∨ T i.1 j.1 * H i.2 j.2= -1
    rcases signs i.2 j.2 with h|h <;> dsimp [T] <;> split <;> simp [h]
  · change (T ⊗ₖ H) * (T.transpose ⊗ₖ H.transpose)=_
    rw [←Matrix.mul_kronecker_mul,gramT,gram,Matrix.smul_kronecker,Matrix.kronecker_smul,
      Matrix.one_kronecker_one,smul_smul]
    simp

/-- The same symmetric construction works at every larger dyadic exponent. -/
theorem all_larger_symmetric_exponents
    {κ n₀ : ℕ} (smooth : ThreeLogSmooth κ n₀) :
    ∃ C : ℕ, ∀ q : ℕ, Odd q → ∀ e : ℕ, 2^(C*3^logStar (q:ℝ)) ≤ e →
      SymmetricHadamardExists (2^e*q) := by
  obtain ⟨C,h⟩ := symmetric_dyadic_order_of_odd_part smooth
  refine ⟨C,fun q odd e he => ?_⟩
  obtain ⟨a,ha,src⟩ := h q odd
  have le := ha.trans he
  clear he
  induction e, le using Nat.le_induction with
  | base => exact src
  | succ e _ ih =>
    simpa [pow_succ,Nat.mul_assoc,Nat.mul_comm,Nat.mul_left_comm] using symmetric_doubling ih

end
end ButsonTowers.ShortIntervalSymmetric
