import ButsonTowers.ThinSourceOperations

namespace ButsonTowers.MultiplicativeOrders

theorem thin_finite {A : Set ℕ} (h : A.Finite) : ThinSources A := by
  refine ⟨2*(A.ncard+1),by positivity,?_⟩
  intro x hx
  have count : (sourceSlice A x).card≤A.ncard := by
    rw [←Set.ncard_coe_finset]
    exact Set.ncard_le_ncard (fun n hn => ((mem_sourceSlice (by linarith)).mp hn).1) h
  have cast : ((sourceSlice A x).card:ℝ)≤A.ncard := by exact_mod_cast count
  have lp : 0<Real.log (2*x) := Real.log_pos (by linarith)
  have z := Real.log_le_sub_one_of_pos (by linarith : 0<2*x)
  apply (le_div_iff₀ lp).mpr
  have h₁ := mul_le_mul_of_nonneg_right cast lp.le
  have h₂ := mul_le_mul_of_nonneg_left z (Nat.cast_nonneg (α:=ℝ) A.ncard)
  nlinarith

theorem thin_finset_union {ι : Type} (s : Finset ι) (B : ι → Set ℕ)
    (h : ∀ i∈s, ThinSources (B i)) : ThinSources (⋃i∈s,B i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using (thin_finite (A:=∅) Set.finite_empty)
  | insert a s ha ih =>
    have tail := ih (fun i hi => h i (Finset.mem_insert_of_mem hi))
    simpa using (h a (by simp)).union tail

/-- Take n/4 from the actual positive orders divisible by four. -/
def normalizedSources (S : Set ℕ) : Set ℕ := {n | 0<n ∧ 4*n∈S}

theorem ThinSources.normalized {S : Set ℕ} (h : ThinSources S) : ThinSources (normalizedSources S) := by
  classical
  obtain ⟨C,hC,bound⟩ := h
  refine ⟨4*C,by positivity,?_⟩
  intro x hx
  have h0 : 0≤x := by linarith
  let f (n:ℕ) := 4*n
  have hf : Function.Injective f := fun _ _ e => Nat.eq_of_mul_eq_mul_left (by decide : 0<4) e
  have sub : (sourceSlice (normalizedSources S) x).image f⊆sourceSlice S (4*x) := by
    rintro _ hn
    obtain ⟨a,ha,rfl⟩ := Finset.mem_image.mp hn
    obtain ⟨hs,hax⟩ := (mem_sourceSlice h0).mp ha
    apply (mem_sourceSlice (by linarith)).mpr
    exact ⟨hs.2,by dsimp [f]; push_cast; linarith⟩
  have card := Finset.card_le_card sub
  rw [Finset.card_image_of_injective _ hf] at card
  have d : 0<Real.log (2*x) := Real.log_pos (by linarith)
  have le : Real.log (2*x)≤Real.log (2*(4*x)) := Real.log_le_log (by linarith) (by linarith)
  have b := bound (4*x) (by linarith)
  have z := div_le_div_of_nonneg_left (by positivity : 0≤C*(4*x)) d le
  calc
    _ ≤ ((sourceSlice S (4*x)).card:ℝ) := by exact_mod_cast card
    _ ≤ C*(4*x)/Real.log (2*(4*x)) := b
    _ ≤ C*(4*x)/Real.log (2*x) := z
    _ = _ := by ring

end ButsonTowers.MultiplicativeOrders
