import ButsonTowers.UnrealRankBound
import ButsonTowers.UnrealFrame631

/-! The modulo-three inequality for the archived representative, using its
actual three triplings, four integral block choices and T631 frame. -/

namespace ButsonTowers.UnrealRank

def cInt : Matrix Three Three ℤ := !![0,1,-1; -1,0,1; 1,-1,0]

def intStep (s : ℤ×ℤ) (i j : Three) : ℤ×ℤ :=
  (s.2, s.1*(1 : Matrix Three Three ℤ) i j+s.2*cInt i j)

private def castPair (s : ℤ×ℤ) : F×F := (s.1,s.2)

private def signs (s : ℤ×ℤ) : Prop := (s.1=1 ∨ s.1= -1) ∧ (s.2=1 ∨ s.2= -1)

private theorem step_sign {s : ℤ×ℤ} (h : signs s) (i j : Three) : signs (intStep s i j) := by
  obtain ⟨a,b⟩ := s
  obtain ⟨ha,hb⟩ := h
  change a=1 ∨ a= -1 at ha
  change b=1 ∨ b= -1 at hb
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;>
    fin_cases i <;> fin_cases j <;> unfold signs <;> decide

private theorem cast_step (s : ℤ×ℤ) (i j : Three) :
    castPair (intStep s i j)=step (castPair s).1 (castPair s).2 i j := by
  have hc (i j : Three) : (cInt i j : F)=cyc i j := by fin_cases i <;> fin_cases j <;> decide
  apply Prod.ext <;> simp [castPair,intStep,step,ones,Matrix.one_apply,hc]

def intSteps (s : ℤ×ℤ) (i j : Axis) :=
  intStep (intStep (intStep s i.1.1 j.1.1) i.1.2 j.1.2) i.2 j.2

private theorem cast_steps (s : ℤ×ℤ) (i j : Axis) :
    castPair (intSteps s i j)=threeSteps (castPair s).1 (castPair s).2 i j := by
  simp only [intSteps,cast_step,threeSteps]

private def pick (s : ℤ×ℤ) (p q : ℤ) := if s.1=s.2 then s.1*p else s.2*q

private theorem pick_mod {s : ℤ×ℤ} (hs : signs s) (p q : ℤ) :
    ((pick s p q : ℤ) : F) = (castPair s).1*((p-q)/2 : F)+(castPair s).2*((p+q)/2 : F) := by
  obtain ⟨a,b⟩ := s
  obtain ⟨ha,hb⟩ := hs
  change a=1 ∨ a= -1 at ha
  change b=1 ∨ b= -1 at hb
  obtain ⟨f₁,f₂,f₃,f₄⟩ := palette (p:F) (q:F)
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;>
    simp [pick,castPair] <;> first | exact f₁.symm | exact f₂.symm |
      simpa only [sub_eq_add_neg] using f₃.symm | simpa only [sub_eq_add_neg] using f₄.symm

abbrev SavedIndex := Index (Fin 13) FrameIndex
def savedP : Matrix FrameIndex FrameIndex ℤ := frameU-frameV
def savedQ : Matrix FrameIndex FrameIndex ℤ := frameU+frameV

/-- This is the archived integer matrix with the three tripling digits moved
ahead of the seed index on both axes. The common frame coordinates are last. -/
def savedRepresentative : Matrix SavedIndex SavedIndex ℤ :=
  fun (p,(i,f)) (q,(j,g)) =>
    pick (intSteps (Data.unreal13AInt i j,Data.unreal13BInt i j) p q) (savedP f g) (savedQ f g)

/-- Integral form of the four-entry substitution for the archived frame. -/
theorem saved_entry (p q : Axis) (i j : Fin 13) (f g : FrameIndex) :
    let s := intSteps (Data.unreal13AInt i j,Data.unreal13BInt i j) p q
    savedRepresentative (p,i,f) (q,j,g) = -(s.1 * frameV f g) + s.2 * frameU f g := by
  let s := intSteps (Data.unreal13AInt i j,Data.unreal13BInt i j) p q
  have hs : signs (Data.unreal13AInt i j,Data.unreal13BInt i j) :=
    ⟨Data.unreal13A_int_sign i j,Data.unreal13B_int_sign i j⟩
  have ht : signs s := step_sign (step_sign (step_sign hs _ _) _ _) _ _
  change pick s (savedP f g) (savedQ f g) = -(s.1 * frameV f g) + s.2 * frameU f g
  rcases ht.1 with ha|ha <;> rcases ht.2 with hb|hb <;>
    simp [pick,ha,hb,savedP,savedQ] <;> ring

theorem saved_mod : savedRepresentative.map (Int.cast : ℤ → F) =
    printedEndpoint (savedP.map (Int.cast : ℤ → F)) (savedQ.map (Int.cast : ℤ → F)) := by
  ext ⟨p,i,f⟩ ⟨q,j,g⟩
  have hs : signs (Data.unreal13AInt i j,Data.unreal13BInt i j) :=
    ⟨Data.unreal13A_int_sign i j,Data.unreal13B_int_sign i j⟩
  have ht : signs (intSteps (Data.unreal13AInt i j,Data.unreal13BInt i j) p q) :=
    step_sign (step_sign (step_sign hs p.1.1 q.1.1) p.1.2 q.1.2) p.2 q.2
  have h := pick_mod ht (savedP f g) (savedQ f g)
  rw [cast_steps] at h
  exact h

theorem saved_rank_le : (savedRepresentative.map (Int.cast : ℤ → F)).rank ≤ 393744 := by
  rw [saved_mod]
  apply printed_rank_885924
  · simp [FrameIndex,Fintype.card_prod,ZMod.card]
  · let U := frameU.map (Int.cast : ℤ → F)
    have hs : savedP.map (Int.cast : ℤ → F)+savedQ.map (Int.cast : ℤ → F)=(2:F) • U := by
      ext i j
      simp [U,savedP,savedQ]
      ring
    rw [hs,Matrix.transpose_smul,Matrix.smul_mul,Matrix.mul_smul]
    have hz : U*U.transpose=0 := frameU_gram_mod_three
    rw [hz,smul_zero,smul_zero]

/-- Even arbitrary ternary left and right factors cannot carry this
representative to the reduction of any skew matrix in the stated order.
In particular no signed row and column permutations do so. -/
theorem saved_cannot_give_skew (K : Matrix (Fin 885924) (Fin 885924) ℤ)
    (gram : K*K.transpose=(885924:ℕ) • 1) (skew : K+K.transpose=(2:ℕ) • 1)
    (L : Matrix (Fin 885924) SavedIndex F) (R : Matrix SavedIndex (Fin 885924) F) :
    L*(savedRepresentative.map (Int.cast : ℤ → F))*R ≠ K.map (Int.cast : ℤ → F) := by
  intro eq
  have low := (Matrix.rank_mul_le_left (L*(savedRepresentative.map (Int.cast : ℤ → F))) R).trans
    ((Matrix.rank_mul_le_right L _).trans saved_rank_le)
  rw [eq,SkewRank.skew_885924 F K gram skew] at low
  omega

end ButsonTowers.UnrealRank
