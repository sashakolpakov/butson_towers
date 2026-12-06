import ButsonTowers.TensorSectionSwitches
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset

namespace ButsonTowers.TensorSectionSwitches
variable {R I : Type*} [Ring R]

private def bit (b : Bool) (x : R) := if b then -x else x

private def SignedOnly (A B : Matrix I I R) : Prop :=
  ∃ (p q : Equiv.Perm I) (u v : I → Bool),
    ∀i j,B i j=bit (u i) (bit (v j) (A (p i) (q j)))

private theorem signed_refl (A : Matrix I I R) : SignedOnly A A :=
  ⟨Equiv.refl _,Equiv.refl _,fun _ => false,fun _ => false,fun _ _ => rfl⟩

private theorem signed_symm {A B : Matrix I I R} (h : SignedOnly A B) : SignedOnly B A := by
  obtain ⟨p,q,u,v,h⟩ := h
  refine ⟨p.symm,q.symm,u ∘ p.symm,v ∘ q.symm,fun i j => ?_⟩
  rw [h]; simp only [Equiv.apply_symm_apply,Function.comp_apply]
  cases u (p.symm i) <;> cases v (q.symm j) <;> simp [bit]

private theorem signed_trans {A B C : Matrix I I R} (h : SignedOnly A B) (g : SignedOnly B C) :
    SignedOnly A C := by
  obtain ⟨p,q,u,v,h⟩ := h
  obtain ⟨p',q',u',v',g⟩ := g
  refine ⟨p'.trans p,q'.trans q,fun i => u' i != u (p' i),fun j => v' j != v (q' j),fun i j => ?_⟩
  rw [g,h]
  simp only [Equiv.trans_apply]
  cases u' i <;> cases v' j <;> cases u (p' i) <;> cases v (q' j) <;> simp [bit]

private theorem signed_transpose {A B : Matrix I I R} (h : SignedOnly A B) :
    SignedOnly A.transpose B.transpose := by
  obtain ⟨p,q,u,v,h⟩ := h
  refine ⟨q,p,v,u,fun i j => ?_⟩
  change B j i=_
  rw [h]
  cases u j <;> cases v i <;> simp [bit,Matrix.transpose_apply]

/-- Independent signed row and column permutations, together with transposition. -/
def signedEquiv (A B : Matrix I I R) : Prop := SignedOnly A B ∨ SignedOnly A.transpose B

theorem signedEquiv_equivalence : Equivalence (@signedEquiv R I _) := by
  constructor
  · exact fun A => Or.inl (signed_refl A)
  · rintro A B (h|h)
    · exact Or.inl (signed_symm h)
    · exact Or.inr (signed_transpose (signed_symm h))
  · rintro A B C (h|h) (g|g)
    · exact Or.inl (signed_trans h g)
    · exact Or.inr (signed_trans (signed_transpose h) g)
    · exact Or.inr (signed_trans h g)
    · exact Or.inl (signed_trans (signed_transpose h) g)

/-- The relation is precisely membership in the orbit parametrized by
a transpose bit, two permutations, and two sets of signs. -/
theorem signedEquiv_iff_relabel (A B : Matrix I I R) :
    signedEquiv A B ↔ B∈Set.range (relabel A) := by
  constructor
  · rintro (⟨p,q,u,v,h⟩|⟨p,q,u,v,h⟩)
    · refine ⟨⟨false,(p,q),u,v⟩,?_⟩
      ext i j; rw [h]; cases e : u i <;> cases f : v j <;> simp [relabel,bit,e,f]
    · refine ⟨⟨true,(p,q),u,v⟩,?_⟩
      ext i j; rw [h]; cases e : u i <;> cases f : v j <;> simp [relabel,bit,e,f]
  · rintro ⟨⟨flag,⟨p,q⟩,u,v⟩,rfl⟩
    cases flag with
    | false =>
      left; refine ⟨p,q,u,v,fun i j => ?_⟩
      cases e : u i <;> cases f : v j <;> simp [relabel,bit,e,f]
    | true =>
      right; refine ⟨p,q,u,v,fun i j => ?_⟩
      cases e : u i <;> cases f : v j <;> simp [relabel,bit,e,f]

variable {n s : ℕ}

/-- Two configurations represent the same class when their output matrices
are equivalent in the full space of signed squares. -/
def switchSetoid (D : Matrix (ZMod n) (ZMod n) R) (s : ℕ) : Setoid (Choices n s) :=
  Setoid.comap (switched D) ⟨signedEquiv,signedEquiv_equivalence⟩

noncomputable def switchClassCount (D : Matrix (ZMod n) (ZMod n) R) (s : ℕ) : ℕ :=
  Nat.card (Quotient (switchSetoid D s))

/-- Count only the equivalence classes represented by the given donor family. -/
theorem switched_classes_lower [NeZero n] [CharZero R] (D : Matrix (ZMod n) (ZMod n) R)
    (hs : s≤n) (sign : ∀i j,D i j=1 ∨ D i j= -1) :
    2^(n*s) ≤ switchClassCount D s*(2*(2^n*n.factorial)^2) := by
  classical
  let Q := Quotient (switchSetoid D s)
  letI : Fintype Q := Fintype.ofFinite Q
  let c : Choices n s → Q := Quotient.mk _
  let fiber (z : Q) := Finset.univ.filter (fun x => c x = z)
  have cover : Finset.univ.card=∑z : Q,(fiber z).card :=
    Finset.card_eq_sum_card_fiberwise (f:=c) (by simp)
  have each (z : Q) : (fiber z).card ≤ 2*(2^n*n.factorial)^2 := by
    let P := {v : Choices n s | switched D v∈Set.range (relabel (switched D z.out))}
    have sub : ↑(fiber z)⊆P := by
      intro v hv
      have h : c v=z := (Finset.mem_filter.mp hv).2
      have e : c z.out=c v := (Quotient.out_eq z).trans h.symm
      have rel : signedEquiv (switched D z.out) (switched D v) := Quotient.exact e
      exact (signedEquiv_iff_relabel _ _).1 rel
    rw [←Set.ncard_coe_finset]
    exact (Set.ncard_le_ncard sub (Set.toFinite _)).trans (switched_in_orbit_le D _ hs sign)
  calc
    _ = (Finset.univ : Finset (Choices n s)).card := by
      simp [Choices,ZMod.card,← pow_mul,Nat.mul_comm]
    _ = _ := cover
    _ ≤ ∑ _ : Q, 2*(2^n*n.factorial)^2 := Finset.sum_le_sum fun z _ => each z
    _ = _ := by simp [switchClassCount,Q,Nat.card_eq_fintype_card]

/-- A direct real logarithmic estimate, using only n! ≤ n^n. -/
theorem switched_classes_log_lower [NeZero n] [CharZero R] (D : Matrix (ZMod n) (ZMod n) R)
    (hs : s≤n) (sign : ∀i j,D i j=1 ∨ D i j= -1) :
    (n:ℝ)*s*Real.log 2 - Real.log 2 - 2*n*Real.log (2*n) ≤ Real.log (switchClassCount D s) := by
  let K := switchClassCount D s
  have low := switched_classes_lower D hs sign
  have kpos : 0<K := by
    by_contra! hz
    have eq : switchClassCount D s=0 := Nat.eq_zero_of_le_zero hz
    rw [eq,zero_mul] at low
    exact (not_le_of_gt (by positivity : 0<2^(n*s))) low
  have crude : 2^(n*s) ≤ K*(2*(2^n*n^n)^2) := low.trans <| by
    gcongr; exact Nat.factorial_le_pow n
  have pos : (0:ℝ)<n := by exact_mod_cast NeZero.pos n
  have kp : (0:ℝ)<K := by exact_mod_cast kpos
  have rh : (2:ℝ)^(n*s) ≤ (K:ℝ)*(2*(2^n*(n:ℝ)^n)^2) := by exact_mod_cast crude
  have lh := Real.log_le_log (by positivity) rh
  rw [Real.log_mul (by positivity) (by positivity),Real.log_mul (by norm_num) (by positivity),
    Real.log_pow,Real.log_pow,Real.log_mul (by positivity) (by positivity),Real.log_pow,Real.log_pow] at lh
  rw [Real.log_mul (by norm_num) pos.ne']
  change _ ≤ Real.log (K:ℝ)
  push_cast at lh
  linarith only [lh]

end ButsonTowers.TensorSectionSwitches
