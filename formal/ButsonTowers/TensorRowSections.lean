import ButsonTowers.TensorSectionNorm
import ButsonTowers.TensorSectionSwitches

namespace ButsonTowers.TensorRowSections
open Matrix TensorSectionSwitches TensorSectionNorm
open scoped Matrix

variable {n s : ℕ} [NeZero n]

/-- Positions that can be chosen independently by row i. -/
def cyclicMask (n s : ℕ) (i : ZMod n) : Finset (ZMod n) :=
  Finset.univ.image (fun r : Fin s => i+(r.val:ZMod n))

omit [NeZero n] in
theorem cyclicMask_rows (i : ZMod n) : (cyclicMask n s i).card≤s := by
  exact (Finset.card_image_le).trans_eq (by simp)

theorem cyclicMask_columns (j : ZMod n) :
    (Finset.univ.filter (fun i => j∈cyclicMask n s i)).card≤s := by
  let reverse := Finset.univ.image (fun r : Fin s => j-(r.val:ZMod n))
  have sub : (Finset.univ.filter (fun i => j∈cyclicMask n s i))⊆reverse := by
    intro i hi
    obtain ⟨r,_,hr⟩ := Finset.mem_image.mp (Finset.mem_filter.mp hi).2
    apply Finset.mem_image.mpr ⟨r,Finset.mem_univ _,?_⟩
    change i+(r.val:ZMod n)=j at hr
    rw [←hr,add_sub_cancel_right]
  exact (Finset.card_le_card sub).trans (Finset.card_image_le.trans_eq (by simp))

private theorem outside {i j : ZMod n} (h : j∉cyclicMask n s i) : s≤(j-i).val := by
  by_contra! lt
  apply h
  apply Finset.mem_image.mpr ⟨⟨(j-i).val,lt⟩,Finset.mem_univ _,?_⟩
  simp

/-- Every private row choice obeys the same energy bound, including a
choice that flips an arbitrary subset of the allowed entries in each row. -/
theorem cyclic_perturbation (D : Matrix (ZMod n) (ZMod n) ℝ) (v : Choices n s)
    (sign : SignEntries D) (x : ZMod n→ℝ) :
    energy ((switched D v-D) *ᵥ x)≤(2*(s:ℝ))^2*energy x :=
  sign_mask_sq D (switched D v) (cyclicMask n s) s cyclicMask_rows cyclicMask_columns
    sign (switched_sign D v sign) (fun _ _ h => switched_of_outside D v (outside h)) x

/-- The gain estimate is uniform over all row choices. -/
theorem cyclic_gain (D : Matrix (ZMod n) (ZMod n) ℝ) (v : Choices n s)
    (sign : SignEntries D) {a b : ℝ}
    (donor : ∀ x : ZMod n→ℝ, a*size x≤size (D *ᵥ x) ∧ size (D *ᵥ x)≤b*size x)
    (x : ZMod n→ℝ) :
    (a-2*s)*size x≤size (switched D v *ᵥ x) ∧ size (switched D v *ᵥ x)≤(b+2*s)*size x :=
  sign_mask_gain D (switched D v) (cyclicMask n s) s cyclicMask_rows cyclicMask_columns
    sign (switched_sign D v sign) (fun _ _ h => switched_of_outside D v (outside h)) donor x

end ButsonTowers.TensorRowSections
