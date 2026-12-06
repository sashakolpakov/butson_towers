import ButsonTowers.ShortIntervals

namespace ButsonTowers.ShortIntervalMultiplicity
noncomputable section
variable {n : ℕ}
abbrev Square (n : ℕ) := Matrix (Fin n) (Fin n) ℚ

def normalize (H : Square n) (r c : Fin n) : Square n :=
  fun i j => H i j * H i c * H r j * H r c

private theorem sign_sq {x : ℚ} (h : x=1 ∨ x= -1) : x*x=1 := by rcases h with h|h <;> simp [h]
private theorem sign_product {x y : ℚ} (a : x=1 ∨ x= -1) (b : y=1 ∨ y= -1) :
    x*y=1 ∨ x*y= -1 := by rcases a with h|h <;> rcases b with k|k <;> simp [h,k]

theorem normalize_row (H : Square n) (sh : IsSignMatrix H) (r c j) : normalize H r c r j=1 := by
  unfold normalize
  nlinarith only [sign_sq (sh r j), sign_sq (sh r c),congrArg (fun t : ℚ => t*(H r c*H r c)) (sign_sq (sh r j))]

theorem normalize_col (H : Square n) (sh : IsSignMatrix H) (r c i) : normalize H r c i c=1 := by
  unfold normalize
  calc
    _ = (H i c*H i c)*(H r c*H r c) := by ring
    _ = 1 := by rw [sign_sq (sh i c),sign_sq (sh r c),one_mul]

theorem normalize_hadamard (H : Square n) (sh : IsHadamard H) (r c) :
    IsHadamard (normalize H r c) := by
  refine ⟨sh.1,fun i j => sign_product (sign_product (sign_product (sh.2.1 i j)
    (sh.2.1 i c)) (sh.2.1 r j)) (sh.2.1 r c),?_⟩
  ext i j
  have eq (x : Fin n) :
      normalize H r c i x*normalize H r c j x=H i c*H j c*(H i x*H j x) := by
    unfold normalize
    calc
      _ = (H i c*H j c*(H i x*H j x))*(H r x*H r x)*(H r c*H r c) := by ring
      _ = _ := by rw [sign_sq (sh.2.1 r x),sign_sq (sh.2.1 r c)]; ring
  have gram := congrArg (fun M : Square n => M i j) sh.2.2
  simp only [Matrix.mul_apply,Matrix.transpose_apply,Matrix.smul_apply,Matrix.one_apply] at gram ⊢
  rw [show (∑ x, normalize H r c i x*normalize H r c j x)=
      H i c*H j c*(∑ x, H i x*H j x) by simp only [eq,Finset.mul_sum],gram]
  by_cases h : i=j
  · subst j
    simp [sign_sq (sh.2.1 i c)]
  · simp [h]

def mark (x : ℚ) : ℚ := (x+1)/2

/-- With the distinguished point and block still adjoined, each other
point lies on 2u blocks and two such points share u blocks. Removing the
all-positive border subtracts one from both parameters. -/
structure Design (u : ℕ) (H : Square n) (z : Fin n) : Prop where
  order : n=4*u
  signs : IsSignMatrix H
  borderRow : ∀ i, H z i=1
  borderCol : ∀ i, H i z=1
  pointSize : ∀ i, i≠z → ∑ j, mark (H i j)=2*(u:ℚ)
  blockSize : ∀ j, j≠z → ∑ i, mark (H i j)=2*(u:ℚ)
  incidence : ∀ i j, i≠z → j≠z → i≠j → ∑ c, mark (H i c)*mark (H j c)=(u:ℚ)

private theorem row_dot (H : Square n) (h : IsHadamard H) (i j : Fin n) (ne:i≠j) :
    ∑ c, H i c*H j c=0 := by
  have eq := congrArg (fun M : Square n => M i j) h.2.2
  simpa [Matrix.mul_apply,Matrix.transpose_apply,Matrix.smul_apply,Matrix.one_apply,ne] using eq

private theorem transpose_hadamard (H : Square n) (h : IsHadamard H) : IsHadamard H.transpose := by
  have hn : (Fintype.card (Fin n):ℚ)≠0 := by exact_mod_cast h.1.ne'
  have one : H*((Fintype.card (Fin n):ℚ)⁻¹ • H.transpose)=1 := by
    rw [Matrix.mul_smul,h.2.2,smul_smul,inv_mul_cancel₀ hn,one_smul]
  have reverse := mul_eq_one_comm.mp one
  refine ⟨h.1,fun i j => h.2.1 j i,?_⟩
  rw [Matrix.transpose_transpose]
  have rs := congrArg (fun X : Square n => (Fintype.card (Fin n):ℚ) • X) reverse
  simpa only [Matrix.smul_mul,smul_smul,mul_inv_cancel₀ hn,one_smul] using rs

private theorem row_sum (H : Square n) (h : IsHadamard H) (z i : Fin n)
    (b : ∀j,H z j=1) (ne:i≠z) : ∑c,H i c=0 := by simpa [b] using row_dot H h i z ne

private theorem marks (H : Square n) (i : Fin n) :
    2*(∑ j, mark (H i j)) = (∑ j, H i j)+n := by
  rw [Finset.mul_sum]
  have eq (j : Fin n) : 2*mark (H i j)=H i j+1 := by unfold mark; ring
  simp [eq,Finset.sum_add_distrib]

private theorem paired_marks (H : Square n) (i j : Fin n) :
    4*(∑ c, mark (H i c)*mark (H j c)) =
      (∑c,H i c*H j c)+(∑c,H i c)+(∑c,H j c)+n := by
  rw [Finset.mul_sum]
  have eq (c : Fin n) : 4*(mark (H i c)*mark (H j c)) =
      H i c*H j c+H i c+H j c+1 := by unfold mark; ring
  simp [eq,Finset.sum_add_distrib]

theorem design_of_hadamard (u : ℕ) (H : Square n) (h : IsHadamard H) (hn : n=4*u)
    (z : Fin n) (br : ∀j,H z j=1) (bc : ∀i,H i z=1) : Design u H z := by
  have dim : (n:ℚ)=4*(u:ℚ) := by exact_mod_cast hn
  refine ⟨hn,h.2.1,br,bc,?_,?_,?_⟩
  · intro i ne
    have m := marks H i
    rw [row_sum H h z i br ne,dim] at m
    linarith
  · intro j ne
    have b : ∀i,H.transpose z i=1 := bc
    have m := marks H.transpose j
    rw [row_sum H.transpose (transpose_hadamard H h) z j b ne,dim] at m
    change 2*(∑ i, mark (H i j))=_ at m
    linarith
  · intro i j hi hj ne
    have m := paired_marks H i j
    rw [row_dot H h i j ne,row_sum H h z i br hi,row_sum H h z j br hj,dim] at m
    linarith

theorem Design.hadamard {u : ℕ} {H : Square n} {z : Fin n} (d : Design u H z) :
    IsHadamard H := by
  have ord : (n:ℚ)=4*(u:ℚ) := by exact_mod_cast d.order
  have sums (i : Fin n) (ne:i≠z) : ∑j,H i j=0 := by
    have m := marks H i
    rw [d.pointSize i ne] at m
    linarith
  refine ⟨by simpa using (Nat.zero_lt_of_lt z.isLt),d.signs,?_⟩
  ext i j
  simp only [Matrix.mul_apply,Matrix.transpose_apply,Matrix.smul_apply,Matrix.one_apply]
  by_cases ne : i=j
  · subst j
    simp [sign_sq (d.signs i _)]
  · simp only [if_neg ne,smul_zero]
    by_cases hi : i=z
    · subst i
      simpa [d.borderRow] using sums j (Ne.symm ne)
    by_cases hj : j=z
    · subst j
      simpa [d.borderRow] using sums i ne
    have m := paired_marks H i j
    rw [d.incidence i j hi hj ne,sums i hi,sums j hj] at m
    linarith

private theorem mark_eq_if {x : ℚ} (sign : x=1 ∨ x= -1) :
    mark x=if x=1 then 1 else 0 := by rcases sign with h|h <;> norm_num [mark,h]

/-- Counts in the ordinary incidence table, after deleting its border. -/
theorem Design.core_parameters {u : ℕ} {H : Square n} {z : Fin n} (d : Design u H z) :
    (∀ i, i≠z → ((Finset.univ.erase z).filter (fun j => H i j=1)).card+1=2*u) ∧
    (∀ j, j≠z → ((Finset.univ.erase z).filter (fun i => H i j=1)).card+1=2*u) ∧
    ∀ i j, i≠z → j≠z → i≠j →
      ((Finset.univ.erase z).filter (fun c => H i c=1 ∧ H j c=1)).card+1=u := by
  classical
  have count (f : Fin n → ℚ) (P : Fin n → Prop) [DecidablePred P]
      (hf : ∀i,f i=if P i then 1 else 0) (fz : f z=1) :
      (∑ i,f i)=(((Finset.univ.erase z).filter P).card:ℚ)+1 := by
    calc
      (∑i,f i) = (∑i ∈ Finset.univ.erase z,f i)+f z :=
        (Finset.sum_erase_add _ _ (Finset.mem_univ z)).symm
      _ = _ := by rw [fz]; simp [hf,Finset.sum_boole]
  refine ⟨?_,?_,?_⟩
  · intro i ne
    have h := count (fun j=>mark (H i j)) (fun j=> H i j=1)
      (fun j => mark_eq_if (d.signs i j)) (by norm_num [mark,d.borderCol])
    rw [d.pointSize i ne] at h
    exact_mod_cast h.symm
  · intro j ne
    have h := count (fun i=>mark (H i j)) (fun i=> H i j=1)
      (fun i => mark_eq_if (d.signs i j)) (by norm_num [mark,d.borderRow])
    rw [d.blockSize j ne] at h
    exact_mod_cast h.symm
  · intro i j hi hj ne
    have h := count (fun c=>mark (H i c)*mark (H j c)) (fun c=>H i c=1 ∧ H j c=1)
      (fun c => by
        rw [mark_eq_if (d.signs i c),mark_eq_if (d.signs j c)]
        by_cases a : H i c=1 <;> by_cases b : H j c=1 <;> simp [a,b])
      (by norm_num [mark,d.borderCol])
    rw [d.incidence i j hi hj ne] at h
    exact_mod_cast h.symm

end
end ButsonTowers.ShortIntervalMultiplicity
