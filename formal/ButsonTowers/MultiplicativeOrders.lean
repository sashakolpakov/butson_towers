import ButsonTowers.Existence
import Mathlib.Data.Nat.Factors
import Mathlib.Data.Set.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.NormNum

/-! The completed-matrix product cost and the shifted-prime monoid in
*New Hadamard orders via multiplicative functions*. The Paley and
Agayan--Sarukhanyan existence inputs are explicit theorem parameters. -/

namespace ButsonTowers.MultiplicativeOrders

/-- Leaf expansions for the three cited product rules, Kronecker, and doubling.
The indices are the number of input matrices and the exponent on their normalized product. -/
inductive ProductCost : ℕ → ℕ → Prop where
  | leaf : ProductCost 1 0
  | binary {k c} : ProductCost k c → ProductCost (k+1) (c+1)
  | four {k c} : ProductCost k c → ProductCost (k+3) (c+2)
  | twelve {k c} : ProductCost k c → ProductCost (k+11) (c+7)
  | kronecker {k c} : ProductCost k c → ProductCost (k+1) (c+2)
  | double {k c} : ProductCost k c → ProductCost k (c+1)

theorem cost_lower_bound {k c : ℕ} (h : ProductCost k c) : 7*k ≤ 11*c+7 := by
  induction h <;> omega

private theorem attainable_counts (b f t : ℕ) :
    ProductCost (1+b+3*f+11*t) (b+2*f+7*t) := by
  induction t with
  | succ t ih =>
    convert ProductCost.twelve ih using 1 <;> omega
  | zero =>
    simp only [Nat.mul_zero, Nat.add_zero]
    induction f with
    | succ f ih =>
      convert ProductCost.four ih using 1 <;> omega
    | zero =>
      simp only [Nat.mul_zero, Nat.add_zero]
      induction b with
      | zero => exact ProductCost.leaf
      | succ b ih =>
        convert ProductCost.binary ih using 1
        omega

/-- The exact minimum over all arities in the manuscript, including the two
extra operations. The division rounds up the fraction 7(k−1)/11. -/
theorem least_product_cost (k : ℕ) (hk : 0 < k) :
    IsLeast {c | ProductCost k c} ((7*(k-1)+10)/11) := by
  constructor
  · let r := (k-1)%11
    have hr : r < 11 := Nat.mod_lt _ (by decide)
    have hc : r%3 + 2*(r/3) = (7*r+10)/11 := by
      interval_cases r <;> decide
    have he : k-1 = r + 11*((k-1)/11) := (Nat.mod_add_div _ _).symm
    change ProductCost k _
    convert attainable_counts (r%3) (r/3) ((k-1)/11) using 1 <;> omega
  · intro c h
    have := cost_lower_bound h
    omega

/-- A positive integer represented as a product of shifts of odd primes.
The same prime may occur arbitrarily many times. -/
inductive ShiftedProduct : ℕ → Prop where
  | one : ShiftedProduct 1
  | mul {p n : ℕ} : p.Prime → p ≠ 2 → ShiftedProduct n → ShiftedProduct ((p+1)*n)

def primeValue (p : ℕ) : ℕ := if p = 2 then 4 else p+1

/-- Ford's function on positive inputs. Its value at zero is immaterial. -/
def fordValue (n : ℕ) : ℕ := (n.primeFactorsList.map primeValue).prod

theorem fordValue_one : fordValue 1 = 1 := by simp [fordValue]

theorem fordValue_prime {p : ℕ} (hp : p.Prime) : fordValue p = primeValue p := by
  simp [fordValue, Nat.primeFactorsList_prime hp]

theorem fordValue_mul {a b : ℕ} (ha : a ≠ 0) (hb : b ≠ 0) :
    fordValue (a*b) = fordValue a * fordValue b := by
  simpa [fordValue] using ((Nat.perm_primeFactorsList_mul ha hb).map primeValue).prod_eq

theorem fordValue_prime_pow {p : ℕ} (hp : p.Prime) (e : ℕ) :
    fordValue (p^e) = primeValue p ^ e := by
  induction e with
  | zero => simp [fordValue_one]
  | succ e ih => rw [pow_succ, fordValue_mul (pow_ne_zero _ hp.ne_zero) hp.ne_zero,
                     ih, fordValue_prime hp, pow_succ]

theorem fordValue_ge {n : ℕ} (hn : n ≠ 0) : n ≤ fordValue n := by
  have aux (l : List ℕ) : l.prod ≤ (l.map primeValue).prod := by
    induction l with
    | nil => simp
    | cons p l ih =>
      simp only [List.prod_cons, List.map_cons]
      apply Nat.mul_le_mul _ ih
      by_cases hp : p = 2 <;> simp [primeValue, hp]
  simpa [fordValue, Nat.prod_primeFactorsList hn] using aux n.primeFactorsList

theorem prime_differences : {v | ∃ p : ℕ, p.Prime ∧ fordValue p-p = v} = {1, 2} := by
  ext v
  constructor
  · rintro ⟨p, hp, rfl⟩
    rw [fordValue_prime hp]
    by_cases h : p = 2 <;> simp [primeValue, h]
  · intro hv
    rcases (show v=1 ∨ v=2 by simpa using hv) with rfl | rfl
    · exact ⟨3, by decide, by decide +kernel⟩
    · exact ⟨2, by decide, by decide +kernel⟩

/-- Equality of the two sets of *distinct* values. Representatives of
the same product never contribute a second order. -/
theorem shiftedProduct_iff_fordValue (n : ℕ) :
    ShiftedProduct n ↔ ∃ j : ℕ, 0 < j ∧ fordValue j = n := by
  constructor
  · intro hn
    induction hn with
    | one => exact ⟨1, by decide, fordValue_one⟩
    | @mul p m hp hodd _ ih =>
      obtain ⟨j, hj, rfl⟩ := ih
      refine ⟨p*j, Nat.mul_pos hp.pos hj, ?_⟩
      simp [fordValue_mul hp.ne_zero hj.ne', fordValue_prime hp, primeValue, hodd]
  · rintro ⟨j, _, rfl⟩
    have aux (l : List ℕ) (hl : ∀ p ∈ l, Nat.Prime p) :
        ShiftedProduct (l.map primeValue).prod := by
      induction l with
      | nil => exact ShiftedProduct.one
      | cons p l ih =>
        have hp := hl p (by simp)
        have ht := ih fun x hx => hl x (by simp [hx])
        by_cases he : p=2
        · simpa [he, primeValue] using
            (ShiftedProduct.mul (p:=3) (by decide) (by decide) ht)
        · simpa [primeValue, he] using ShiftedProduct.mul hp he ht
    exact aux j.primeFactorsList (fun _ => Nat.prime_of_mem_primeFactorsList)

def ScaledOrders (h : ℕ) : Set ℕ := (fun n => h*n) '' {n | ShiftedProduct n}

/-- The existence half of the Ford-family theorem, from the two classical
matrix constructions used in the manuscript. No counting hypothesis is needed. -/
theorem hadamard_of_mem_scaledOrders
    (paley : ∀ p : ℕ, p.Prime → p ≠ 2 → HadamardExists (2*(p+1)))
    (binary : ∀ a b : ℕ, 0 < a → 0 < b → HadamardExists (4*a) →
      HadamardExists (4*b) → HadamardExists (8*a*b))
    {h n : ℕ} (hh : 0 < h) (h4 : 4 ∣ h) (base : HadamardExists h)
    (hn : n ∈ ScaledOrders h) : HadamardExists n := by
  obtain ⟨m, hm, rfl⟩ := hn
  obtain ⟨a, rfl⟩ := h4
  change ShiftedProduct m at hm
  induction hm generalizing a with
  | one => simpa using base
  | @mul p m hp hodd _ ih =>
    obtain ⟨b, hb⟩ := hp.odd_of_ne_two hodd
    have h1 := paley p hp hodd
    have h2 : HadamardExists (4*(b+1)) := by
      convert h1 using 1
      omega
    have h3 := binary a (b+1) (by omega) (by omega) base h2
    have h4 : HadamardExists (4*(2*a*(b+1))) := by
      convert h3 using 1
      ring
    have ha : 0 < a := by omega
    have h5 := ih (a := 2*a*(b+1)) (by positivity) h4
    convert h5 using 1
    rw [hb]
    ring

def orderBin (S : Set ℕ) (x y : ℝ) : Set ℕ :=
  {n | n ∈ S ∧ x < (n : ℝ) ∧ (n : ℝ) ≤ y}

/-- Scaling Ford values gives an exact equality of interval counts, even
when distinct primes lead to the same value and the endpoints are nonintegral. -/
theorem scaledOrders_bin (h : ℕ) (hh : 0 < h) (x y : ℝ) :
    (orderBin (ScaledOrders h) x y).ncard =
      (orderBin {n | ∃ j : ℕ, 0 < j ∧ fordValue j=n} (x/h) (y/h)).ncard := by
  have hr : (0 : ℝ) < h := by exact_mod_cast hh
  have eqs : orderBin (ScaledOrders h) x y = (fun n : ℕ => h*n) ''
      orderBin {n | ∃ j : ℕ, 0 < j ∧ fordValue j=n} (x/h) (y/h) := by
    ext n
    constructor
    · rintro ⟨⟨m, hm, rfl⟩, hlow, hhigh⟩
      refine ⟨m, ⟨(shiftedProduct_iff_fordValue m).mp hm, ?_, ?_⟩, rfl⟩
      · apply (div_lt_iff₀ hr).mpr
        simpa [mul_comm] using hlow
      · apply (le_div_iff₀ hr).mpr
        simpa [mul_comm] using hhigh
    · rintro ⟨m, ⟨hm, hlow, hhigh⟩, rfl⟩
      refine ⟨⟨m, (shiftedProduct_iff_fordValue m).mpr hm, rfl⟩, ?_, ?_⟩
      · simpa [mul_comm] using (div_lt_iff₀ hr).mp hlow
      · simpa [mul_comm] using (le_div_iff₀ hr).mp hhigh
  rw [eqs]
  apply Set.InjOn.ncard_image
  intro a _ b _ hab
  exact Nat.eq_of_mul_eq_mul_left hh hab

end ButsonTowers.MultiplicativeOrders
