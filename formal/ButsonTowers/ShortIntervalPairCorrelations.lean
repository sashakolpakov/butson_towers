import ButsonTowers.GroupAlgebra
import Mathlib.Algebra.BigOperators.Finsupp.Basic
import Mathlib.Algebra.BigOperators.Fin

namespace ButsonTowers.ShortIntervalPairs
noncomputable section
variable {s q : ℕ}

/-- The Laurent coefficients of a binary word multiplied by its reverse. -/
def autocorrelation {a : ℕ} (w : Fin a → ℚ) : ℤ →₀ ℚ :=
  ∑j,∑k,Finsupp.single ((k.val:ℤ)-j.val) (w j*w k)

def placed {α G : Type} [Fintype α] [DecidableEq G] (p : α → G) (w : α → ℚ) (x : G) : ℚ :=
  ∑j, if x=p j then w j else 0

theorem placed_value {α G : Type} [Fintype α] [DecidableEq G] (p : α → G)
    (inject : Function.Injective p) (w : α → ℚ) (j : α) : placed p w (p j)=w j := by
  classical
  simp [placed,inject.eq_iff]

theorem placed_absent {α G : Type} [Fintype α] [DecidableEq G] (p : α → G)
    (w : α → ℚ) (x : G) (none : ∀j,x≠p j) : placed p w x=0 := by simp [placed,none]

private theorem doubleCorrelation {α G : Type} [Fintype α] [AddCommGroup G] [Fintype G]
    [DecidableEq G] (p : α→G) (w : α→ℚ) (d : G) :
    (∑t, placed p w t*placed p w (t+d))=∑ j, ∑ k, if p j+d=p k then w j*w k else 0 := by
  classical
  let term (t : G) (j k : α) := (if t=p j then w j else 0)*(if t+d=p k then w k else 0)
  have swap (j) : (∑t,∑k,term t j k) = ∑k,∑t,term t j k := Finset.sum_comm
  calc
    _ = ∑t,∑j,∑k,term t j k := by
      simp only [placed,term,Finset.sum_mul,Finset.mul_sum]
      exact Finset.sum_congr rfl (fun t _=> Finset.sum_comm)
    _ = ∑j,∑k,∑t,term t j k := by rw [Finset.sum_comm]; simp only [swap]
    _ = _ := by
      apply Finset.sum_congr rfl
      intro j _
      apply Finset.sum_congr rfl
      intro k _
      rw [Finset.sum_eq_single (p j)]
      · simp [term,mul_ite]
      · intro t _ ne
        simp [term,ne]
      · simp

private def pick {G : Type} [DecidableEq G] (cast : ℤ → G) (d : G) : (ℤ→₀ℚ) →+ ℚ :=
  Finsupp.liftAddHom (fun k=> if cast k=d then AddMonoidHom.id ℚ else 0)

private theorem pick_single {G : Type} [DecidableEq G] (cast : ℤ→G) (d : G) (k : ℤ) (v : ℚ) :
    pick cast d (Finsupp.single k v)=if cast k=d then v else 0 := by
  rw [pick,Finsupp.liftAddHom_apply_single]
  split <;> rfl

private theorem load {a q : ℕ} [NeZero q] (w : Fin a → ℚ) (start d : ZMod q) :
    (∑t, placed (fun j : Fin a=>start+j.val) w t * placed (fun j : Fin a=>start+j.val) w (t+d))=
    pick (fun k:ℤ=>(k:ZMod q)) d (autocorrelation w) := by
  classical
  rw [doubleCorrelation]
  simp only [autocorrelation,map_sum,pick_single,Int.cast_sub,Int.cast_natCast]
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro k _
  congr 1
  apply propext
  constructor <;> intro h
  · exact sub_eq_iff_eq_add.mpr (by simpa [add_assoc,add_comm,add_left_comm] using (add_left_cancel (show start+((j.val:ZMod q)+d)=start+k.val by simpa [add_assoc] using h)).symm)
  · have h' := sub_eq_iff_eq_add.mp h
    rw [h']
    abel

theorem cyclic_correlations {a : Fin s → ℕ} [NeZero q] (u v : (i : Fin s) → Fin (a i) → ℚ)
    (starts : Fin s → ZMod q) (w : ℚ)
    (raw : (∑i,(autocorrelation (u i)+autocorrelation (v i)))=Finsupp.single 0 w) (d : ZMod q) :
    (∑i, ((∑t,placed (fun j : Fin (a i)=>starts i+j.val) (u i) t *
                 placed (fun j : Fin (a i)=>starts i+j.val) (u i) (t+d))+
          (∑t,placed (fun j : Fin (a i)=>starts i+j.val) (v i) t *
                 placed (fun j : Fin (a i)=>starts i+j.val) (v i) (t+d))))=if d=0 then w else 0 := by
  simp only [load,←map_add,←map_sum,raw,pick_single,Int.cast_zero]
  by_cases eq : d=0 <;> simp [eq,Ne.symm]

end
end ButsonTowers.ShortIntervalPairs
