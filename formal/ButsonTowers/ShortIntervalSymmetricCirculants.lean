import ButsonTowers.ShortIntervalSymmetricAssembly
import ButsonTowers.GoethalsSeidelEntry

namespace ButsonTowers.ShortIntervalSymmetric
noncomputable section
open GroupAlgebra GoethalsSeidel
variable {k : ℕ} {G : Type} [AddCommGroup G] [Fintype G] [DecidableEq G]

private def evenPart (f : G → ℚ) (t : G) : ℚ := (f t+f (-t))/2
private def oddPart (f : G → ℚ) (t : G) : ℚ := (f t-f (-t))/2
private def ref (f : G → ℚ) := regular f * reflection

private theorem ref_sym (f : G → ℚ) : (ref f).transpose=ref f := by
  ext i j
  simp only [ref,Matrix.transpose_apply,regular_reflection_apply]
  congr 1
  abel

private theorem ref_mul (f g : G → ℚ) : ref f*ref g=regular f*regular (involution g) := by
  rw [ref,ref,mul_assoc,reflection_sandwich]

private theorem even_reverse (f : G → ℚ) : involution (evenPart f)=evenPart f := by
  funext x
  simp [involution,evenPart,add_comm]

private theorem odd_reverse (f : G → ℚ) : involution (oddPart f)= -(oddPart f) := by
  funext x
  simp only [involution,oddPart,neg_neg,Pi.neg_apply]
  ring

private theorem split_norm (f : G → ℚ) :
    ref (evenPart f)*ref (evenPart f) + ref (oddPart f)*ref (oddPart f) =
      regular f*(regular f).transpose := by
  have plus : evenPart f+oddPart f=f := by
    funext x
    change (f x+f (-x))/2+(f x-f (-x))/2=f x
    ring
  have minus : evenPart f+ (-oddPart f)=involution f := by
    funext x
    change (f x+f (-x))/2+ -((f x-f (-x))/2)=f (-x)
    ring
  rw [ref_mul,ref_mul,even_reverse,odd_reverse,regular_neg,mul_neg,←regular_involution]
  have lf : regular f=regular (evenPart f)+regular (oddPart f) := by rw [←regular_add,plus]
  have rt : regular (involution f)=regular (evenPart f)+ -regular (oddPart f) := by
    rw [←minus,regular_add,regular_neg]
  rw [lf,rt]
  simp only [mul_add,add_mul,mul_neg]
  rw [regular_mul_comm (oddPart f) (evenPart f)]
  abel

private def Signed (a : ℚ) := a=1 ∨ a= -1

private theorem split_sign {f : G → ℚ} (t : G) (hs : Signed (f t)) (ht : Signed (f (-t))) :
    (Signed (evenPart f t) ∧ oddPart f t=0) ∨
    (Signed (oddPart f t) ∧ evenPart f t=0) := by
  rcases hs with h|h <;> rcases ht with g|g <;> norm_num [Signed,evenPart,oddPart,h,g]

/-- Separate a support partition into its even and odd parts. A support and
its reflected support have the same label at every position. -/
def reflectedPartition (f : Fin k → G → ℚ)
    (place : ∀ t, ∃ i, (f i t=1 ∨ f i t= -1) ∧ (f i (-t)=1 ∨ f i (-t)= -1) ∧
      ∀ j, j≠i → f j t=0 ∧ f j (-t)=0)
    (gram : (∑ i, regular (f i)*(regular (f i)).transpose)=(Fintype.card G:ℚ) • 1) :
    Reflected k G := by
  let A := fun i => ref (evenPart (f i))
  let B := fun i => ref (oddPart (f i))
  refine ⟨A,B,fun i => ref_sym _,fun i => ref_sym _,?_,?_,?_,?_,?_⟩
  · intro i j
    simp only [A,ref_mul,even_reverse]
    apply regular_mul_comm
  · intro i j
    simp only [B,ref_mul,odd_reverse,regular_neg,mul_neg]
    rw [regular_mul_comm (oddPart (f i)) (oddPart (f j))]
  · intro i j
    simp only [A,B,ref_mul,even_reverse,odd_reverse,regular_neg,mul_neg]
    rw [regular_mul_comm (evenPart (f i)) (oddPart (f j))]
  · intro x y
    let t := -y-x
    obtain ⟨i,hi,ht,other⟩ := place t
    have av (j) : A j x y=evenPart (f j) t := regular_reflection_apply _ _ _
    have bv (j) : B j x y=oddPart (f j) t := regular_reflection_apply _ _ _
    have zeros (j) (ne : j≠i) : A j x y=0 ∧ B j x y=0 := by
      obtain ⟨h,g⟩ := other j ne
      simp [av,bv,evenPart,oddPart,h,g]
    rcases split_sign t hi ht with h|h
    · refine ⟨Sum.inl i,by simpa only [Sum.elim_inl,av,Signed] using h.1,?_⟩
      rintro (j|j) ne
      · exact (zeros j (fun e => ne (congrArg Sum.inl e))).1
      · by_cases e : j=i
        · subst j
          exact (bv i).trans h.2
        · exact (zeros j e).2
    · refine ⟨Sum.inr i,by simpa only [Sum.elim_inr,bv,Signed] using h.1,?_⟩
      rintro (j|j) ne
      · by_cases e : j=i
        · subst j
          exact (av i).trans h.2
        · exact (zeros j e).1
      · exact (zeros j (fun e => ne (congrArg Sum.inr e))).2
  · rw [←Finset.sum_add_distrib]
    simpa only [A,B,split_norm] using gram

end
end ButsonTowers.ShortIntervalSymmetric
