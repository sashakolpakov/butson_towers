import ButsonTowers.ShortIntervalPairCorrelations

namespace ButsonTowers.ShortIntervalPairs
noncomputable section
variable {s : ℕ} (a : Fin s → ℕ)
abbrev Cycle := ZMod (2*(∑i,a i)+1)
abbrev Site := (i : Fin s) × Fin (a i)

def start (i : Fin s) : Cycle a :=
  ((∑ j : Fin i.val,a (Fin.castLE i.isLt.le j)) + 1 : ℕ)

def positive (p : Site a) : Cycle a := (((finSigmaFinEquiv p).val+1 : ℕ) : Cycle a)

theorem positive_val (p : Site a) : (positive a p).val=(finSigmaFinEquiv p).val+1 := by
  apply ZMod.val_natCast_of_lt
  have bound := (finSigmaFinEquiv p).isLt
  omega

theorem positive_start (i : Fin s) (j : Fin (a i)) :
    positive a ⟨i,j⟩=start a i + (j.val:Cycle a) := by
  simp [positive,start,finSigmaFinEquiv_apply,Nat.cast_add,add_assoc,add_left_comm,add_comm]

theorem positive_injective : Function.Injective (positive a) := by
  intro j k h
  have val := congrArg ZMod.val h
  simp only [positive_val,Nat.add_right_cancel_iff] at val
  exact finSigmaFinEquiv.injective (Fin.ext val)

theorem positive_ne_zero (p : Site a) : positive a p≠0 := by
  intro h
  have := congrArg ZMod.val h
  simp [positive_val] at this

theorem positive_ne_negative (p t : Site a) : positive a p≠ -positive a t := by
  intro h
  letI : NeZero (positive a t) := ⟨positive_ne_zero a t⟩
  have val := congrArg ZMod.val h
  rw [ZMod.val_neg_of_ne_zero,positive_val,positive_val] at val
  have := (finSigmaFinEquiv p).isLt
  have := (finSigmaFinEquiv t).isLt
  omega

theorem cycle_cases (t : Cycle a) :
    t=0 ∨ (∃p,t=positive a p) ∨ ∃p,t= -positive a p := by
  classical
  by_cases h : t=0
  · exact Or.inl h
  right
  have first (y : Cycle a) (ne : y≠0) (lo : y.val≤∑i,a i) :
      ∃p,y=positive a p := by
    have pos : 0<y.val := by
      by_contra! z
      exact ne (ZMod.val_injective _ (by simpa using z))
    let j : Fin (∑i,a i) := ⟨y.val-1,by omega⟩
    refine ⟨finSigmaFinEquiv.symm j,ZMod.val_injective _ ?_⟩
    rw [positive_val,Equiv.apply_symm_apply]
    change y.val=y.val-1+1
    omega
  by_cases lo : t.val≤∑i,a i
  · exact Or.inl (first t h lo)
  · letI : NeZero t := ⟨h⟩
    have far : (-t).val≤∑i,a i := by rw [ZMod.val_neg_of_ne_zero]; omega
    obtain ⟨p,hp⟩ := first (-t) (neg_ne_zero.mpr h) far
    exact Or.inr ⟨p,by simpa using congrArg Neg.neg hp⟩

end
end ButsonTowers.ShortIntervalPairs
