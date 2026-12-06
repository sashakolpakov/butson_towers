import ButsonTowers.ShortIntervalSymmetricCirculants

namespace ButsonTowers.ShortIntervalPairs
noncomputable section
open GroupAlgebra
variable {s : ℕ} {G : Type} [AddCommGroup G] [Fintype G] [DecidableEq G]

abbrev Labels (s : ℕ) := (Fin s × ZMod 2) ⊕ ZMod 2
def direction (k : ZMod 2) : ℚ := if k=0 then 1 else -1
def layer (k : ZMod 2) (f : G→ℚ) (x : ZMod 2 × G) : ℚ := if x.1=k then f x.2 else 0
def piece (u v : G→ℚ) (k : ZMod 2) (t : G) := u t+direction k*v (-t)

def stored (U V : Fin s→G→ℚ) : Labels s → (ZMod 2 × G) → ℚ
  | .inl (i,k) => layer k (piece (U i) (V i) k)
  | .inr k => layer k coefficientOne

private theorem stationary (k : ZMod 2) (f : G→ℚ) (d : G) :
    (∑x,layer k f x*layer k f (x+(0,d)))=∑t,f t*f (t+d) := by
  rw [Fintype.sum_prod_type,Finset.sum_eq_single k]
  · simp [layer]
  · intro j _ ne
    simp [layer,ne]
  · simp

private theorem other_layer (k a : ZMod 2) (ne : a≠0) (f : G→ℚ) (d : G) :
    (∑x,layer k f x*layer k f (x+(a,d)))=0 := by
  apply Finset.sum_eq_zero
  rintro ⟨j,t⟩ _
  by_cases h : j=k
  · subst j
    simp [layer,ne]
  · simp [layer,h]

private theorem reversed_corr (v : G→ℚ) (d : G) :
    (∑t,v (-t)*v (-(t+d)))=∑t,v t*v (t+d) := by
  apply Fintype.sum_equiv ((Equiv.neg G).trans (Equiv.addRight (-d)))
  intro t
  change v (-t)*v (-(t+d))=v (-t+-d)*v (-t+-d+d)
  have eq : -t+-d= -(t+d) := by abel
  rw [show -t+-d+d= -t by abel,eq,mul_comm]

private theorem sum_piece (u v : G→ℚ) (d : G) :
    (∑k : ZMod 2,∑t,piece u v k t*piece u v k (t+d))=
       2*((∑t,u t*u (t+d))+(∑t,v t*v (t+d))) := by
  change (∑k : Fin 2,∑t,piece u v k t*piece u v k (t+d))=_
  rw [Fin.sum_univ_two,←Finset.sum_add_distrib,←reversed_corr v d,←Finset.sum_add_distrib,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro t _
  change (u t+1*v (-t))*(u (t+d)+1*v (-(t+d)))+(u t+(-1)*v (-t))*(u (t+d)+(-1)*v (-(t+d)))=_
  ring

/-- The two layers have opposite cross terms, and each contributes one
positive singleton. Reversing the second interval preserves its self-correlation. -/
theorem stored_gram (U V : Fin s→G→ℚ) (w : ℚ)
    (hc : ∀d,(∑i, ((∑t,U i t*U i (t+d))+(∑t,V i t*V i (t+d))))=if d=0 then w else 0)
    (order : (Fintype.card (ZMod 2 × G):ℚ)=2*w+2) :
    (∑l,regular (stored U V l)*(regular (stored U V l)).transpose)=(Fintype.card (ZMod 2 × G):ℚ) • 1 := by
  apply sum_regular_gram
  rintro ⟨a,d⟩
  rw [Fintype.sum_sum_type,Fintype.sum_prod_type]
  simp only [stored]
  by_cases eq : a=0
  · subst a
    simp only [stationary,sum_piece]
    rw [←Finset.mul_sum,hc d]
    have sing : (∑t,coefficientOne t*coefficientOne (t+d))=if d=0 then (1:ℚ) else 0 := by
      rw [Finset.sum_eq_single 0]
      · simp [coefficientOne]
      · intro j _ ne; simp [coefficientOne,ne]
      · simp
    simp only [sing,Finset.sum_const,Finset.card_univ,ZMod.card,nsmul_eq_mul]
    rw [order]
    by_cases zero : d=0 <;> simp [zero,Prod.ext_iff]
  · simp [other_layer _ _ eq,eq,Prod.ext_iff]

end
end ButsonTowers.ShortIntervalPairs
