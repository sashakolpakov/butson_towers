import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Defs
import Mathlib.Data.Set.Card
import Mathlib.Tactic

/-! Independent row choices on s prescribed cyclic diagonals. Matrices keep
their row and column labels. No orthogonality assumption enters the count. -/

namespace ButsonTowers.TensorSectionSwitches

abbrev Choices (n s : ℕ) := ZMod n → Fin s → Bool

variable {n s : ℕ} {R : Type*} [Ring R]

/-- A true bit negates the donor entry on this cyclic diagonal. -/
def switched (D : Matrix (ZMod n) (ZMod n) R) (v : Choices n s) :
    Matrix (ZMod n) (ZMod n) R := fun i j =>
  if h : (j-i).val<s then
    if v i ⟨(j-i).val,h⟩ then -(D i j) else D i j
  else D i j

theorem switched_apply_offset (D : Matrix (ZMod n) (ZMod n) R) (v : Choices n s)
    (hs : s≤n) (i : ZMod n) (j : Fin s) :
    switched D v i (i+(j.val:ZMod n)) =
      if v i j then -(D i (i+(j.val:ZMod n))) else D i (i+(j.val:ZMod n)) := by
  simp [switched,ZMod.val_natCast_of_lt (j.isLt.trans_le hs),j.isLt]

theorem switched_of_outside (D : Matrix (ZMod n) (ZMod n) R) (v : Choices n s)
    {i j : ZMod n} (h : s≤(j-i).val) : switched D v i j = D i j := by
  simp [switched,not_lt.mpr h]

theorem switched_sign (D : Matrix (ZMod n) (ZMod n) R) (v : Choices n s)
    (sign : ∀i j,D i j=1 ∨ D i j= -1) (i j : ZMod n) :
    switched D v i j=1 ∨ switched D v i j= -1 := by
  unfold switched
  split_ifs <;> rcases sign i j with h|h <;> simp [h]

/-- Only the entries on the selected diagonals need differ from their negatives. -/
theorem switched_injective_of_separated (D : Matrix (ZMod n) (ZMod n) R) (hs : s≤n)
    (sep : ∀(i : ZMod n) (j : Fin s), D i (i+(j.val:ZMod n))≠ -D i (i+(j.val:ZMod n))) :
    Function.Injective (switched D : Choices n s → _) := by
  intro u v h
  funext i j
  have eq := congrArg (fun M : Matrix (ZMod n) (ZMod n) R => M i (i+(j.val:ZMod n))) h
  change switched D u i _ = switched D v i _ at eq
  rw [switched_apply_offset _ _ hs,switched_apply_offset _ _ hs] at eq
  cases hu : u i j <;> cases hv : v i j <;> simp_all [sep i j,Ne.symm (sep i j)]

theorem switched_injective [CharZero R] (D : Matrix (ZMod n) (ZMod n) R) (hs : s≤n)
    (sign : ∀i j,D i j=1 ∨ D i j= -1) :
    Function.Injective (switched D : Choices n s → _) := by
  apply switched_injective_of_separated _ hs
  intro i j
  rcases sign i (i+(j.val:ZMod n)) with h|h <;> rw [h] <;> norm_num

/-- Exact number of distinct labelled sections for a sign donor. -/
theorem switched_range_card [NeZero n] [CharZero R] (D : Matrix (ZMod n) (ZMod n) R)
    (hs : s≤n) (sign : ∀i j,D i j=1 ∨ D i j= -1) :
    (Set.range (switched D : Choices n s → _)).ncard=2^(n*s) := by
  rw [Set.ncard_range_of_injective (switched_injective D hs sign)]
  simp [Choices,Nat.card_eq_fintype_card,ZMod.card,←pow_mul,Nat.mul_comm]

/-- Independent row and column permutations and sign changes, with optional
transposition. A transformation may have several such descriptions. -/
abbrev RelabelCode (I : Type*) := Bool × (Equiv.Perm I × Equiv.Perm I) × (I → Bool) × (I → Bool)

def relabel {I : Type*} (D : Matrix I I R) (g : RelabelCode I) : Matrix I I R := fun i j =>
  let p := g.2.1.1 i
  let q := g.2.1.2 j
  let z := if g.1 then D q p else D p q
  if g.2.2.1 i != g.2.2.2 j then -z else z

/-- An upper bound for a full signed-permutation-and-transposition orbit,
also valid when the original matrix has symmetries. -/
theorem relabel_range_card_le {I : Type*} [Fintype I] (D : Matrix I I R) :
    (Set.range (relabel D)).ncard ≤ 2*((2^Fintype.card I)*(Fintype.card I).factorial)^2 := by
  classical
  calc
    _ ≤ Nat.card (RelabelCode I)  := by
      rw [←Set.image_univ]
      exact (Set.ncard_image_le (Set.toFinite _)).trans_eq (Set.ncard_univ _)
    _ = _ := by
      simp [RelabelCode,Nat.card_eq_fintype_card,Fintype.card_perm,pow_two]
      ring

/-- This many switch choices at most can be equivalent to any prescribed
matrix, even allowing independent signed permutations and transposition. -/
theorem switched_in_orbit_le [NeZero n] [CharZero R] (D M : Matrix (ZMod n) (ZMod n) R)
    (hs : s≤n) (sign : ∀i j,D i j=1 ∨ D i j= -1) :
    {v : Choices n s | switched D v ∈ Set.range (relabel M)}.ncard ≤ 2*(2^n*n.factorial)^2 := by
  classical
  let f := (switched D : Choices n s → _)
  let U := {v : Choices n s | f v ∈ Set.range (relabel M)}
  have hsub : f '' U ⊆ Set.range (relabel M) := by rintro _ ⟨v,hv,rfl⟩; exact hv
  have hfin : (Set.range (relabel M)).Finite := Set.finite_range _
  have inj : Set.InjOn f U := (switched_injective D hs sign).injOn
  change U.ncard≤_
  rw [← inj.ncard_image]
  exact (Set.ncard_le_ncard hsub hfin).trans (by simpa [ZMod.card] using relabel_range_card_le M)

end ButsonTowers.TensorSectionSwitches
