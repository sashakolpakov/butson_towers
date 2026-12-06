import ButsonTowers.Data.NearWilliamson.Core
import ButsonTowers.FieldSpence

/-! Four archived repeated-source inputs for the recovered-order table.
Bit x is set iff the published first row has a minus sign at x, indexed from zero.
The Lean kernel checks the complete periodic norm and tail symmetry. -/

namespace ButsonTowers.KnownOrderInputs
open Data
open scoped BigOperators
set_option maxRecDepth 1000000
set_option maxHeartbeats 0

private def negativeBits : ℕ → Fin 4 → ℕ
  | 35, i => ![0x79932d8a8, 0x7f84f21ff, 0x69539ca97, 0x54d8f1b2b] i
  | 65, i => ![0x11646fa61d6bc8cf4, 0xd37d7013203afb2c, 0x8b180ed7adc06344, 0x164a381a85607149a] i
  | 95, i => ![0x4fd83430967931247ddc3b96, 0x1e44510df3abd5cfb08a2278, 0x3c42db0ada9c395b50db423c, 0x122bc4d46e4002762b23d448] i
  | 133, i => ![0x2729f1881f3da96b083916f6d14198922, 0x129f3a580836aa859e68555b0406973e53, 0xc97047603c57adcced7a8f01b883a4c1, 0xb89a5e6448e205f4cbe811c4899e96475] i
  | _, _ => 0

private def row (w : ℕ) (i : Fin 4) (x : ℕ) : ℤ :=
  if (negativeBits w i).testBit x then -1 else 1

theorem known_quad {w : ℕ} [NeZero w] (hw : w ∈ [35,65,95,133]) :
    AmicableQuad (nearMatrices w (row w)) (4*(Fintype.card (ZMod w) : ℚ)) := by
  rw [ZMod.card]
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hw
  rcases hw with rfl | rfl | rfl | rfl <;>
    apply near_matrices_quad <;> decide +kernel

/-- Three disjoint singleton rows form a T source of length three. -/
theorem length_three_seed {q : ℕ} (hp : q.Prime) (hm : q%4=1) :
    HadamardExists (6*(q+1)) := by
  let codes := fun x : ℕ => 2*x
  let b := fun (i : Fin 4) (x : ZMod 3) => unitCode (codes x.val) i
  have hb : checkCodesBound 3 codes = true := by decide +kernel
  have hc : checkCodeCorr 3 codes = true := by decide +kernel
  have h := prime_power_spence_from_t (p:=3) (fun i x => (b i x : ℚ))
    (cast_int_corr b (code_corr_sound hb hc))
    (cast_int_onehot b (fun x => unitCode_onehot _ (codes_bound_sound hb _ x.val_lt)))
    hp.isPrimePow hm 0
  simpa using h

end ButsonTowers.KnownOrderInputs
