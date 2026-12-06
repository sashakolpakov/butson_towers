import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

namespace ButsonTowers.TensorSectionNorm
open Matrix
open scoped Matrix

variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ]

def energy {α : Type*} [Fintype α] (x : α → ℝ) : ℝ := ∑ i, (x i)^2
noncomputable def size {α : Type*} [Fintype α] (x : α → ℝ) : ℝ := Real.sqrt (energy x)

theorem energy_nonneg {α : Type*} [Fintype α] (x : α → ℝ) : 0≤energy x :=
  Finset.sum_nonneg fun i _ => sq_nonneg (x i)

private theorem count_columns (mask : ι → Finset κ) (s : ℕ)
    (cols : ∀ j, (Finset.univ.filter (fun i => j∈mask i)).card≤s) (x : κ→ℝ) :
    (∑ i, ∑ j∈mask i, (x j)^2) ≤ s*energy x := by
  classical
  have expand (i : ι) : (∑ j∈mask i, (x j)^2) = ∑ j, if j∈mask i then (x j)^2 else 0 := by
    rw [←Finset.sum_filter]; simp
  simp_rw [expand]
  rw [Finset.sum_comm,energy,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  rw [←Finset.sum_filter,Finset.sum_const,nsmul_eq_mul]
  exact mul_le_mul_of_nonneg_right (by exact_mod_cast cols j) (sq_nonneg _)

/-- A row and a column degree bound on the allowed changes gives a
uniform operator bound on all filling choices. -/
theorem schur_mask_sq (E : Matrix ι κ ℝ) (mask : ι → Finset κ) (s : ℕ)
    (rows : ∀ i, (mask i).card≤s) (cols : ∀ j, (Finset.univ.filter (fun i => j∈mask i)).card≤s)
    (outside : ∀ i j, j∉mask i → E i j=0) (bounded : ∀ i j, |E i j|≤2) (x : κ→ℝ) :
    energy (E *ᵥ x) ≤ (2*(s:ℝ))^2 * energy x := by
  classical
  have rowBound (i : ι) : ((E *ᵥ x) i)^2 ≤ 4*s*(∑ j∈mask i, (x j)^2) := by
    have restricted : (E *ᵥ x) i=∑ j∈mask i,E i j*x j := by
      change (∑ j,E i j*x j)=_
      symm
      apply Finset.sum_subset (Finset.subset_univ _)
      intro j _ h; simp [outside i j h]
    have caps : (∑ j∈mask i,(E i j)^2) ≤ 4*s := by
      calc
        _ ≤ ∑ _j∈mask i, (4:ℝ) := by
          apply Finset.sum_le_sum
          intro j _
          have h := abs_le.mp (bounded i j)
          nlinarith [mul_nonneg (sub_nonneg.mpr h.2) (sub_nonneg.mpr h.1)]
        _ = (mask i).card*4 := by simp
        _ ≤ 4*s := by linarith [show ((mask i).card:ℝ)≤s by exact_mod_cast rows i]
    rw [restricted]
    exact (Finset.sum_mul_sq_le_sq_mul_sq (mask i) (E i) x).trans
      (mul_le_mul_of_nonneg_right caps (Finset.sum_nonneg (fun _ _ => sq_nonneg _)))
  calc
    _ ≤ ∑ i,4*(s:ℝ)*(∑ j∈mask i,(x j)^2) := Finset.sum_le_sum (fun i _ => rowBound i)
    _ = 4*s*(∑ i,∑ j∈mask i,(x j)^2) := (Finset.mul_sum ..).symm
    _ ≤ 4*s*(s*energy x) := mul_le_mul_of_nonneg_left (count_columns mask s cols x) (by positivity)
    _ = _ := by ring

def SignEntries (A : Matrix ι κ ℝ) : Prop := ∀i j,A i j=1 ∨ A i j= -1

theorem sign_mask_sq (A B : Matrix ι κ ℝ) (mask : ι → Finset κ) (s : ℕ)
    (rows : ∀ i, (mask i).card≤s) (cols : ∀ j, (Finset.univ.filter (fun i => j∈mask i)).card≤s)
    (signA : SignEntries A) (signB : SignEntries B) (same : ∀i j, j∉mask i → B i j=A i j)
    (x : κ→ℝ) : energy ((B-A) *ᵥ x) ≤ (2*(s:ℝ))^2 * energy x := by
  apply schur_mask_sq _ mask s rows cols
  · intro i j hj; simp [same i j hj]
  · intro i j
    rcases signA i j with a|a <;> rcases signB i j with b|b <;> norm_num [a,b]

private theorem size_nonneg {α : Type*} [Fintype α] (x : α→ℝ) : 0≤size x := Real.sqrt_nonneg _
private theorem size_sq {α : Type*} [Fintype α] (x : α→ℝ) : (size x)^2=energy x :=
  Real.sq_sqrt (energy_nonneg x)

private theorem size_triangle {α : Type*} [Fintype α] (u v : α→ℝ) :
    size (u+v) ≤ size u+size v := by
  have e : energy (u+v) = energy u+2*(∑i,u i*v i)+energy v := by
    simp only [energy,Pi.add_apply,add_sq,Finset.sum_add_distrib,mul_assoc,Finset.mul_sum]
  have cs : (∑i,u i*v i) ≤ size u*size v := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ u v
  have h : size (u+v)^2 ≤ (size u+size v)^2 := by
    rw [size_sq,e,add_sq,size_sq,size_sq]; linarith
  exact (sq_le_sq₀ (size_nonneg _) (add_nonneg (size_nonneg _) (size_nonneg _))).mp h

theorem sign_mask_size (A B : Matrix ι κ ℝ) (mask : ι → Finset κ) (s : ℕ)
    (rows : ∀ i, (mask i).card≤s) (cols : ∀ j, (Finset.univ.filter (fun i => j∈mask i)).card≤s)
    (signA : SignEntries A) (signB : SignEntries B) (same : ∀i j, j∉mask i → B i j=A i j)
    (x : κ→ℝ) : size ((B-A) *ᵥ x) ≤ 2*s*size x := by
  apply (sq_le_sq₀ (size_nonneg _) (mul_nonneg (by positivity) (size_nonneg _))).mp
  rw [mul_pow,size_sq,size_sq]
  exact sign_mask_sq A B mask s rows cols signA signB same x

/-- If the original matrix A has lower and upper gain a and b, every
admitted sign filling B has gain in [a-2s,b+2s]. -/
theorem sign_mask_gain (A B : Matrix ι κ ℝ) (mask : ι → Finset κ) (s : ℕ)
    (rows : ∀ i, (mask i).card≤s) (cols : ∀ j, (Finset.univ.filter (fun i => j∈mask i)).card≤s)
    (signA : SignEntries A) (signB : SignEntries B) (same : ∀i j, j∉mask i → B i j=A i j)
    {a b : ℝ} (donor : ∀x : κ→ℝ, a*size x≤size (A *ᵥ x) ∧ size (A *ᵥ x)≤b*size x)
    (x : κ→ℝ) : (a-2*s)*size x≤size (B *ᵥ x) ∧ size (B *ᵥ x)≤(b+2*s)*size x := by
  have perturb := sign_mask_size A B mask s rows cols signA signB same x
  have reverse := sign_mask_size B A mask s rows cols signB signA (fun i j h => (same i j h).symm) x
  have hi := size_triangle (A *ᵥ x) ((B-A) *ᵥ x)
  have lo := size_triangle (B *ᵥ x) ((A-B) *ᵥ x)
  simp only [Matrix.sub_mulVec,add_sub_cancel] at hi lo perturb reverse
  constructor <;> linarith [(donor x).1,(donor x).2]

end ButsonTowers.TensorSectionNorm
