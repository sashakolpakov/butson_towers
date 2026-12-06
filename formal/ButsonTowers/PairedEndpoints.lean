import ButsonTowers.PairedAssembly
import ButsonTowers.PairedDesign
import ButsonTowers.FieldSpence
import Mathlib.Tactic.NormNum.Prime

/-! The paired-design family and the fifteen prime instances in the
construction manuscript. The finite list checks only arithmetic. Its
matrix witnesses come from a uniform proof. -/

namespace ButsonTowers.PairedEndpoints

open PairedDesign PairedTransfer

theorem field_family (R F : Type) [Field R] [Fintype R] [DecidableEq R]
    [Field F] [Fintype F] [DecidableEq F] (hrmod : Fintype.card R % 4=1)
    (hq : Fintype.card F = 5 * Fintype.card R + 6) :
    HadamardExists (8*Fintype.card F) := by
  classical
  have hchar : ringChar R ≠ 2 := fun h => by
    have he := FiniteField.even_card_of_char_two h
    omega
  obtain ⟨d,hd⟩ := quadraticChar_exists_neg_one hchar
  let K := QuadraticStarter.Rep R
  letI : Nonempty K := ⟨⟨0, by simp⟩⟩
  have hc : 2 * Fintype.card K = Fintype.card R+1 := QuadraticStarter.twice_card d hd
  have hqmod : Fintype.card F % 4 = 3 := by omega
  let A := QuadraticStarter.repeated d
  obtain ⟨hA,hEq⟩ := QuadraticStarter.repeated_amicable hrmod hd
  apply field_transfer F (pairedMatrix A) (substituted_paired A hA hEq) hqmod
  simp only [Fintype.card_prod, Fintype.card_fin]
  change 10 * Fintype.card K + 1 = Fintype.card F
  omega

theorem family {r : ℕ} (hr : r.Prime) (hrmod : r%4=1) (hq : (5*r+6).Prime) :
    HadamardExists (8*(5*r+6)) := by
  letI : Fact r.Prime := ⟨hr⟩
  letI : Fact (5*r+6).Prime := ⟨hq⟩
  simpa using field_family (ZMod r) (ZMod (5*r+6)) (by simpa using hrmod) (by simp)

def primeParameters : List ℕ := [653,673,1069,1117,1373,1381,1657,1877,2017,
  2053,2153,2213,2281,2293,2297]

def listedOrders : List ℕ := [26168,26968,42808,44728,54968,55288,66328,75128,
  80728,82168,86168,88568,91288,91768,91928]

private theorem arithmetic (r : ℕ) (hr : r ∈ primeParameters) :
    r.Prime ∧ r%4=1 ∧ (5*r+6).Prime := by
  simp [primeParameters] at hr
  rcases hr with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  all_goals norm_num

private theorem table : listedOrders = primeParameters.map (fun r => 8*(5*r+6)) := by decide +kernel

theorem fifteen_orders (n : ℕ) (hn : n ∈ listedOrders) : HadamardExists n := by
  rw [table] at hn
  obtain ⟨r,hr,rfl⟩ := List.mem_map.mp hn
  obtain ⟨hp,hm,hq⟩ := arithmetic r hr
  exact family hp hm hq

/-- The separate order also claimed by Pender, outside both counted lists. -/
theorem hadamard_41368 : HadamardExists 41368 :=
  family (r:=1033) (by norm_num) (by decide) (by norm_num)

end ButsonTowers.PairedEndpoints
