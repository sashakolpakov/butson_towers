import ButsonTowers.MultiplicativeOrders
import Mathlib.Data.Nat.Log
import Mathlib.Data.Nat.Sqrt
import Mathlib.Tactic

namespace ButsonTowers.MultiplicativeOrders

/-- The first uniform prime-power family and its prime, stage-zero core. -/
def firstFamily (t : ℕ) : Set ℕ :=
  {n | ∃ p e r : ℕ, p.Prime ∧ 0<e ∧ p^e%4=1 ∧ n=2*t*(p^e+1)*(p^e)^r}

def firstPrimeCore (t : ℕ) : Set ℕ :=
  {n | ∃ p : ℕ, p.Prime ∧ p%4=1 ∧ n=2*t*(p+1)}

theorem firstPrimeCore_subset (t : ℕ) : firstPrimeCore t ⊆ firstFamily t := by
  rintro n ⟨p, hp, hmod, rfl⟩
  exact ⟨p,1,0,hp,by decide,by simpa using hmod, by simp⟩

def primesOneModFour : Set ℕ := {p | p.Prime ∧ p%4=1}

/-- The prime number theorem in the progression 1 mod 4 can be applied
directly to these two endpoints. -/
theorem firstPrimeCore_bin (t : ℕ) (ht : 0<t) (x y : ℝ) :
    (orderBin (firstPrimeCore t) x y).ncard =
      (orderBin primesOneModFour (x/(2*t)-1) (y/(2*t)-1)).ncard := by
  let f (p : ℕ) := 2*t*(p+1)
  have hr : 0 < (2:ℝ)*t := by positivity
  have he : ∀ p : ℕ, (f p : ℝ) = ((p:ℝ)+1)*(2*t) := by
    intro p; simp [f]; ring
  have hset : orderBin (firstPrimeCore t) x y =
      f '' orderBin primesOneModFour (x/(2*t)-1) (y/(2*t)-1) := by
    ext n
    constructor
    · rintro ⟨⟨p, hp, hmod, rfl⟩, hx, hy⟩
      change x<(f p : ℝ) at hx
      change (f p : ℝ)≤y at hy
      rw [he] at hx hy
      exact ⟨p, ⟨⟨hp,hmod⟩, by linarith [(div_lt_iff₀ hr).mpr hx],
                             by linarith [(le_div_iff₀ hr).mpr hy]⟩, rfl⟩
    · rintro ⟨p, ⟨⟨hp,hmod⟩,hx,hy⟩, rfl⟩
      refine ⟨⟨p,hp,hmod,rfl⟩, ?_, ?_⟩ <;> rw [he]
      · exact (div_lt_iff₀ hr).mp (by linarith)
      · exact (le_div_iff₀ hr).mp (by linarith)
  rw [hset]
  apply Set.InjOn.ncard_image
  intro p _ q _ heq
  have := Nat.eq_of_mul_eq_mul_left (by omega : 0<2*t) heq
  omega

/-- Explicit error for discarding nonprime powers and positive recurrence
stages in Proposition 4.1. This counts distinct orders even when two parameter
pairs give the same number. -/
theorem firstFamily_error_bound (t X : ℕ) (ht : 0 < t) :
    {n | n ∈ firstFamily t ∧ n ∉ firstPrimeCore t ∧ n ≤ X}.ncard ≤
      2*((Nat.sqrt X+1)*(Nat.log 2 X+1)) := by
  classical
  let grid := Finset.range (Nat.sqrt X+1) ×ˢ Finset.range (Nat.log 2 X+1)
  let high (z : ℕ × ℕ) := 2*t*(z.1^z.2+1)
  let late (z : ℕ × ℕ) := 2*t*(z.1+1)*z.1^z.2
  have inside : {n | n ∈ firstFamily t ∧ n ∉ firstPrimeCore t ∧ n ≤ X} ⊆
      ((grid.image high ∪ grid.image late : Finset ℕ) : Set ℕ) := by
    rintro n ⟨⟨p,e,r,hp,he,hmod,rfl⟩, hnot, hX⟩
    let q := p^e
    have hq : 2 ≤ q := by
      change 2 ≤ p^e
      exact hp.two_le.trans (by simpa using Nat.pow_le_pow_right hp.pos (show 1≤e by omega))
    have hfac : 1 ≤ 2*t := by omega
    change 2*t*(q+1)*q^r ≤ X at hX
    by_cases hr : r=0
    · subst r
      simp only [pow_zero, mul_one] at hX ⊢
      have hetwo : 2 ≤ e := by
        by_contra! hsmall
        have eone : e=1 := by omega
        apply hnot
        exact ⟨p, hp, by simpa [eone] using hmod, by simp [eone]⟩
      have hqx : q ≤ X := by nlinarith
      have hs : p ≤ Nat.sqrt X :=
        Nat.le_sqrt'.mpr ((Nat.pow_le_pow_right hp.pos hetwo).trans hqx)
      have hl : e ≤ Nat.log 2 X :=
        Nat.le_log_of_pow_le (by decide) ((Nat.pow_le_pow_left hp.two_le e).trans hqx)
      apply Finset.mem_union_left
      exact Finset.mem_image.mpr ⟨(p,e), by simp [grid, hs, hl], rfl⟩
    · have hpw : q ≤ q^r := by
        simpa using Nat.pow_le_pow_right (by omega : 0<q) (show 1 ≤ r by omega)
      have hbound : q^r ≤ X := by
        calc
          q^r ≤ (2*t*(q+1))*q^r := Nat.le_mul_of_pos_left _ (by positivity)
          _ ≤ X := hX
      have hs : q ≤ Nat.sqrt X := by
        apply Nat.le_sqrt.mpr
        calc
          q*q ≤ (2*t*(q+1))*q^r := Nat.mul_le_mul (by nlinarith) hpw
          _ ≤ X := hX
      have hl : r ≤ Nat.log 2 X :=
        Nat.le_log_of_pow_le (by decide) ((Nat.pow_le_pow_left hq r).trans hbound)
      apply Finset.mem_union_right
      exact Finset.mem_image.mpr ⟨(q,r), by simp [grid, hs, hl], rfl⟩
  calc
    _ ≤ _ := Set.ncard_le_ncard inside (Finset.finite_toSet _)
    _ ≤ (grid.image high).card+(grid.image late).card := by
      rw [Set.ncard_coe_finset]
      exact Finset.card_union_le _ _
    _ ≤ grid.card + grid.card := Nat.add_le_add Finset.card_image_le Finset.card_image_le
    _ = _ := by simp [grid, two_mul]

/-- The entire closed-interval comparison, including a possible prime order
at the lower endpoint. The comparison on the right counts distinct primes
at precisely the endpoints obtained by undoing the first-family formula. -/
theorem firstFamily_interval_estimate (t X : ℕ) (ht : 0<t) (x y : ℝ) (hy : y≤X) :
    let pc := (orderBin primesOneModFour (x/(2*t)-1) (y/(2*t)-1)).ncard
    let full := {n : ℕ | n ∈ firstFamily t ∧ x≤(n:ℝ) ∧ (n:ℝ)≤y}.ncard
    pc ≤ full ∧ full ≤ pc+1+2*((Nat.sqrt X+1)*(Nat.log 2 X+1)) := by
  let full : Set ℕ := {n | n ∈ firstFamily t ∧ x≤(n:ℝ) ∧ (n:ℝ)≤y}
  let core := orderBin (firstPrimeCore t) x y
  let extra := {n : ℕ | n ∈ firstFamily t ∧ n ∉ firstPrimeCore t ∧ n≤X}
  let edge : Set ℕ := {n | (n:ℝ)=x ∧ n≤X}
  have ffull : full.Finite := (Set.finite_le_nat X).subset fun n hn =>
    Nat.cast_le.mp (hn.2.2.trans hy)
  have fcore : core.Finite := (Set.finite_le_nat X).subset fun n hn =>
    Nat.cast_le.mp (hn.2.2.trans hy)
  have fedge : edge.Finite := (Set.finite_le_nat X).subset fun _ hn => hn.2
  have fextra : extra.Finite := (Set.finite_le_nat X).subset fun _ hn => hn.2.2
  have hed : edge.ncard ≤ 1 := (Set.ncard_le_one fedge).mpr (fun i hi j hj =>
    Nat.cast_injective (R:=ℝ) (hi.1.trans hj.1.symm))
  have co : core ⊆ full := fun _ hn => ⟨firstPrimeCore_subset t hn.1, hn.2.1.le, hn.2.2⟩
  have cover : full ⊆ core ∪ edge ∪ extra := by
    rintro n ⟨hn,hx,hn'⟩
    have lim : n≤X := Nat.cast_le.mp (hn'.trans hy)
    by_cases h : n ∈ firstPrimeCore t
    · rcases hx.eq_or_lt with he|he
      · exact Or.inl (Or.inr ⟨he.symm,lim⟩)
      · exact Or.inl (Or.inl ⟨h,he,hn'⟩)
    · exact Or.inr ⟨hn,h,lim⟩
  have value := firstPrimeCore_bin t ht x y
  change core.ncard = _ at value
  change _≤full.ncard ∧ full.ncard≤_
  rw [← value]
  refine ⟨Set.ncard_le_ncard co ffull, ?_⟩
  calc
    full.ncard ≤ (core ∪ edge ∪ extra).ncard := Set.ncard_le_ncard cover ((fcore.union fedge).union fextra)
    _ ≤ (core∪edge).ncard+extra.ncard := Set.ncard_union_le _ _
    _ ≤ (core.ncard+edge.ncard)+extra.ncard := Nat.add_le_add_right (Set.ncard_union_le _ _) _
    _ ≤ _ := Nat.add_le_add (Nat.add_le_add_left hed _) (firstFamily_error_bound t X ht)

end ButsonTowers.MultiplicativeOrders
