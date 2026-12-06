import ButsonTowers.ShortIntervalPairLayers
import ButsonTowers.ShortIntervalPairPositions

namespace ButsonTowers.ShortIntervalPairs
noncomputable section
open GroupAlgebra
variable {s : ℕ} {a : Fin s → ℕ}

def positioned (w : (i : Fin s) → Fin (a i) → ℚ) (i : Fin s) : Cycle a → ℚ :=
  placed (fun j => positive a ⟨i,j⟩) (w i)

private theorem at_site (w : (i : Fin s) → Fin (a i) → ℚ) (i) (j : Fin (a i)) :
    positioned w i (positive a ⟨i,j⟩)=w i j :=
  placed_value _ (fun k l h=> by simpa using (positive_injective a h)) _ j

private theorem other_site (w : (i : Fin s) → Fin (a i) → ℚ) (j) (p : Site a)
    (ne : j≠p.1) : positioned w j (positive a p)=0 := by
  apply placed_absent
  intro k eq
  exact ne (congrArg Sigma.fst (positive_injective a eq)).symm

private theorem at_negative (w : (i : Fin s) → Fin (a i) → ℚ) (p : Site a) (j) :
    positioned w j (-positive a p)=0 :=
  placed_absent _ _ _ (fun k=> Ne.symm (positive_ne_negative a ⟨j,k⟩ p))

private theorem at_zero (w : (i : Fin s) → Fin (a i) → ℚ) (j) : positioned w j 0=0 :=
  placed_absent _ _ _ (fun k=> Ne.symm (positive_ne_zero a ⟨j,k⟩))

def Occupied {I G : Type} [Neg G] (f : I → G → ℚ) (x : G) : Prop :=
  ∃i, (f i x=1 ∨ f i x= -1) ∧ (f i (-x)=1 ∨ f i (-x)= -1) ∧
    ∀j,j≠i → f j x=0 ∧ f j (-x)=0

private theorem occupied_neg {I G : Type} [InvolutiveNeg G] (f : I→G→ℚ) (x : G)
    (ok : Occupied f x) : Occupied f (-x) := by
  obtain ⟨i,h,k,others⟩ := ok
  exact ⟨i,k,by simpa using h,fun j ne=>by simpa using (others j ne).symm⟩

private theorem exponentTwo (k : ZMod 2) : -k=k := (by decide +kernel : ∀ t : ZMod 2, -t=t) k

private theorem on_positive (u v : (i : Fin s) → Fin (a i) → ℚ)
    (us : ∀i j,u i j=1 ∨ u i j= -1) (vs : ∀i j,v i j=1 ∨ v i j= -1)
    (p : Site a) (k : ZMod 2) :
    Occupied (stored (positioned u) (positioned v)) (k,positive a p) := by
  rcases p with ⟨i,t⟩
  refine ⟨Sum.inl (i,k),?_,?_,?_⟩
  · simpa [stored,layer,piece,at_site,at_negative] using us i t
  · simp only [stored,layer,Prod.fst_neg,Prod.snd_neg,exponentTwo,ite_true,piece,neg_neg,at_site,at_negative,zero_add]
    rcases vs i t with h|h <;> by_cases z : k=0 <;> simp [direction,z,h]
  · rintro (⟨j,l⟩|l) ne
    · by_cases eq : l=k
      · subst l
        have off : j≠i := fun e=>ne (by rw [e])
        have miss (w : (n : Fin s)→Fin (a n)→ℚ) := other_site w j ⟨i,t⟩ off
        simp [stored,layer,piece,exponentTwo,miss,at_negative]
      · simp [stored,layer,exponentTwo,Ne.symm eq]
    · have nz := positive_ne_zero a ⟨i,t⟩
      simp [stored,layer,coefficientOne,nz,exponentTwo]

theorem occupied (u v : (i : Fin s) → Fin (a i) → ℚ)
    (us : ∀i j,u i j=1 ∨ u i j= -1) (vs : ∀i j,v i j=1 ∨ v i j= -1)
    (x : ZMod 2 × Cycle a) : Occupied (stored (positioned u) (positioned v)) x := by
  rcases x with ⟨k,t⟩
  rcases cycle_cases a t with h|⟨p,h⟩|⟨p,h⟩
  · subst t
    refine ⟨Sum.inr k,by simp [stored,layer,coefficientOne],by simp [stored,layer,coefficientOne,exponentTwo],?_⟩
    rintro (⟨i,l⟩|l) ne
    · simp [stored,layer,piece,at_zero,exponentTwo]
    · have nz : k≠l := fun e=>ne (congrArg Sum.inr e.symm)
      simp [stored,layer,nz,exponentTwo]
  · subst t
    exact on_positive u v us vs p k
  · subst t
    simpa [exponentTwo] using occupied_neg _ _ (on_positive u v us vs p k)

def labelEquiv (s : ℕ) : Labels s ≃ Fin (2*s+2) :=
  ((Equiv.sumCongr (finProdFinEquiv.trans (finCongr (Nat.mul_comm s 2)))
    (Equiv.refl (ZMod 2))).trans finSumFinEquiv)

theorem singleton_label {i : Fin (2*s+2)} (hi : (i : ℕ) ≥ 2*s) :
    ∃ k : ZMod 2, (labelEquiv s).symm i=Sum.inr k := by
  cases eq : (labelEquiv s).symm i with
  | inr k => exact ⟨k,rfl⟩
  | inl p =>
    have place := congrArg (labelEquiv s) eq
    simp only [Equiv.apply_symm_apply] at place
    have ht : i.val<2*s := by
      rw [place]
      change (finProdFinEquiv p).val<2*s
      simpa [Nat.mul_comm] using (finProdFinEquiv p).isLt
    omega

end
end ButsonTowers.ShortIntervalPairs
