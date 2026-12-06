import ButsonTowers.ShortIntervalClifford
import Mathlib.Algebra.BigOperators.Ring.Finset

namespace ButsonTowers.ShortIntervalClifford
noncomputable section

/-- Membership in the two shores of an odd-cover biclique, with 'outside'
as the third option. F and G are its two shores. -/
inductive Letter where | E | F | G
  deriving DecidableEq

def Letter.flat : Letter → Flat 16
  | .E => ⟨ButsonTowers.ShortIntervalClifford.E,signE,symE,sqE⟩
  | .F => ⟨ButsonTowers.ShortIntervalClifford.F,signF,symF,sqF⟩
  | .G => ⟨ButsonTowers.ShortIntervalClifford.G,signG,symG,sqG⟩

def crossing : Letter → Letter → ℚ
  | .F,.G | .G,.F => -1
  | _,_ => 1

private theorem swap (u v : Letter) : u.flat.mat*v.flat.mat =
    crossing u v • (v.flat.mat*u.flat.mat) := by
  cases u <;> cases v <;> simp only [Letter.flat,crossing,one_smul,neg_smul]
  all_goals first | rfl | exact mulEF | exact mulEF.symm | exact mulEG | exact mulEG.symm | exact mulFG | rw [mulFG,neg_neg]

variable {h : ℕ}
private abbrev Digits (h : ℕ) := Fin h → Fin 16

private def word (w : Fin h → Letter) : Matrix (Digits h) (Digits h) ℚ :=
  fun x y => ∏ i, (w i).flat.mat (x i) (y i)

private theorem word_mul (a b : Fin h → Letter) (x y : Digits h) :
    (word a*word b) x y = ∏ i, ((a i).flat.mat*(b i).flat.mat) (x i) (y i) := by
  simp only [Matrix.mul_apply,word,←Finset.prod_mul_distrib]
  exact (Fintype.prod_sum (fun i (k : Fin 16) => (a i).flat.mat (x i) k*(b i).flat.mat k (y i))).symm

private theorem word_sign (w : Fin h → Letter) : IsSignMatrix (word w) := by
  intro x y
  let v (i : Fin h) := (w i).flat.mat (x i) (y i)
  have b (S : Finset (Fin h)) : (∏i ∈ S,v i)=1 ∨ (∏i ∈ S,v i)= -1 := by
    induction S using Finset.induction_on with
    | empty => simp
    | insert i S ne ih =>
      rw [Finset.prod_insert ne]
      rcases (w i).flat.sign (x i) (y i) with e|e <;>
        rcases ih with f|f <;> simp [v,e,f]
  exact b _

private theorem word_symm (w : Fin h → Letter) : (word w).transpose=word w := by
  ext x y
  change (∏i, (w i).flat.mat (y i) (x i))=(∏i, (w i).flat.mat (x i) (y i))
  apply Finset.prod_congr rfl
  intro i _
  exact congrArg (fun M : Matrix (Fin 16) (Fin 16) ℚ => M (x i) (y i)) (w i).flat.symm

private theorem word_sq (w : Fin h → Letter) : word w*word w=(16^(h:ℕ):ℚ) • 1 := by
  classical
  ext x y
  rw [word_mul]
  simp only [Flat.sq,Matrix.smul_apply,smul_eq_mul,Finset.prod_mul_distrib]
  by_cases e : x=y
  · subst y
    simp
  · have ne : ∃j, x j≠y j := Function.ne_iff.mp e
    obtain ⟨j,hj⟩ := ne
    have zero : (∏i, (1 : Matrix (Fin 16) (Fin 16) ℚ) (x i) (y i))=0 :=
      Finset.prod_eq_zero (Finset.mem_univ j) (by simp [Matrix.one_apply,hj])
    rw [zero,mul_zero]
    simp [Matrix.one_apply,e]

def crossingProduct (a b : Fin h → Letter) : ℚ := ∏i,crossing (a i) (b i)

private theorem word_swap (a b : Fin h → Letter) :
    word a*word b=crossingProduct a b • (word b*word a) := by
  ext x y
  rw [word_mul,Matrix.smul_apply,word_mul]
  calc
    _ = ∏i, crossing (a i) (b i)*(((b i).flat.mat*(a i).flat.mat) (x i) (y i)) := by
      apply Finset.prod_congr rfl
      intro i _
      exact congrArg (fun M : Matrix (Fin 16) (Fin 16) ℚ=>M (x i) (y i)) (swap (a i) (b i))
    _ = _ := by simp [Finset.prod_mul_distrib,crossingProduct]

private noncomputable def digitEquiv (h : ℕ) : Fin (16^h) ≃ Digits h :=
  Fintype.equivOfCardEq (by simp [Digits])

/-- A biclique assignment in h slots gives a symmetric sign matrix of
order 16^h. Two assignments anticommute exactly when they cross an odd
number of times. -/
noncomputable def tensorWord (w : Fin h → Letter) : Flat (16^h) := by
  let e := digitEquiv h
  refine ⟨(word w).submatrix e e,fun i j=>word_sign w (e i) (e j),?_,?_⟩
  · change (word w).transpose.submatrix e e=_
    rw [word_symm]
  · rw [Matrix.submatrix_mul_equiv,word_sq]
    ext i j
    simp [Matrix.submatrix_apply,Matrix.smul_apply,Matrix.one_apply,e.injective.eq_iff]

theorem tensorWord_swap (a b : Fin h → Letter) :
    (tensorWord a).mat*(tensorWord b).mat =
      crossingProduct a b • ((tensorWord b).mat*(tensorWord a).mat) := by
  change (word a).submatrix _ _ * (word b).submatrix _ _ =
    _ • ((word b).submatrix _ _ * (word a).submatrix _ _)
  rw [Matrix.submatrix_mul_equiv,Matrix.submatrix_mul_equiv,word_swap]
  rfl

end
end ButsonTowers.ShortIntervalClifford
