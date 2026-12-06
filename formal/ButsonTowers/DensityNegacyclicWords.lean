import ButsonTowers.DensityNegaperiodicFamily

namespace ButsonTowers.DensityNegacyclic
open Polynomial
noncomputable section
variable {n : ℕ} [NeZero n]

private def prev (j : Fin n) : Fin n :=
  if j.val=0 then ⟨n-1,by have := NeZero.pos n; omega⟩
  else ⟨j.val-1,by have := j.isLt; omega⟩

/-- Move the last letter to the front and reverse its sign. -/
def negashift (c : Fin n → ℚ) (j : Fin n) : ℚ :=
  if j.val=0 then -c (prev j) else c (prev j)

private theorem column (i j : Fin n) :
    shift n i j=if i=prev j then (if j.val=0 then -1 else 1) else 0 := by
  have hi := i.isLt
  have hj := j.isLt
  have np := NeZero.pos n
  by_cases wrap : j.val=0
  · have no : ¬j.val=i.val+1 := by omega
    have eq : i=prev j ↔ i.val+1=n := by
      rw [prev,if_pos wrap,Fin.ext_iff]
      change i.val=n-1 ↔ i.val+1=n
      omega
    simp only [shift,wrap,and_true,eq,if_true,if_neg (by omega : ¬0=i.val+1)]
  · have no : ¬(i.val+1=n ∧ j.val=0) := fun z => wrap z.2
    have eq : i=prev j ↔ j.val=i.val+1 := by
      rw [prev,if_neg wrap,Fin.ext_iff]
      change i.val=j.val-1 ↔ j.val=i.val+1
      omega
    simp only [shift,if_false,eq,wrap,and_false]

private theorem shift_sum (c : Fin n → ℚ) (j : Fin n) :
    ∑ i, c i*shift n i j=negashift c j := by
  by_cases eq : j.val=0 <;> simp [column,negashift,eq,mul_ite]

private theorem shift_unwrapped (i j : Fin n) (h : i.val+1<n) :
    shift n i j = if j=(⟨i.val+1,h⟩ : Fin n) then 1 else 0 := by
  have first : j.val=i.val+1 ↔ j=(⟨i.val+1,h⟩ : Fin n) := ⟨fun e => Fin.ext e, fun e => congrArg Fin.val e⟩
  have no : ¬(i.val+1=n ∧ j.val=0) := by omega
  simp only [shift,first,no,if_false]

private theorem rows (M : Matrix (Fin n) (Fin n) ℚ) (comm : Commute (shift n) M)
    (i : Fin n) : M i = negashift^[i.val] (M 0) := by
  rcases i with ⟨i,hi⟩
  induction i with
  | zero => rfl
  | succ i ih =>
    have prevlt : i<n := by omega
    have last := ih prevlt
    funext j
    have dot := congrArg (fun T : Matrix (Fin n) (Fin n) ℚ => T ⟨i,prevlt⟩ j) comm.eq
    change (∑ k, shift n ⟨i,prevlt⟩ k*M k j) = ∑ k, M ⟨i,prevlt⟩ k*shift n k j at dot
    simp only [shift_unwrapped ⟨i,prevlt⟩ _ hi,ite_mul,one_mul,zero_mul,
      Finset.sum_ite_eq',Finset.mem_univ,ite_true,shift_sum] at dot
    rw [Function.iterate_succ_apply',←last]
    exact dot

/-- Without crossing the wrap, a simultaneous shift of both indices leaves
each entry of a shift-commuting square unchanged. -/
theorem interior_shift (M : Matrix (Fin n) (Fin n) ℚ) (comm : Commute (shift n) M)
    (i j : Fin n) (hi : i.val+1<n) (hj : j.val+1<n) :
    M ⟨i.val+1,hi⟩ ⟨j.val+1,hj⟩=M i j := by
  have prev_eq : prev (⟨j.val+1,hj⟩:Fin n)=j := by
    apply Fin.ext
    simp [prev]
  have up := congrFun (rows M comm (⟨i.val+1,hi⟩:Fin n)) (⟨j.val+1,hj⟩:Fin n)
  change _=(negashift^[i.val+1] (M 0)) ⟨j.val+1,hj⟩ at up
  rw [Function.iterate_succ_apply',← rows M comm i] at up
  simpa [negashift,prev_eq] using up

private theorem first_power (i j : Fin n) :
    (shift n ^ i.val) 0 j = if j=i then 1 else 0 := by
  rcases i with ⟨i,hi⟩
  induction i generalizing j with
  | zero => simp [Matrix.one_apply,eq_comm]
  | succ i ih =>
    have prevlt : i<n := by omega
    rw [pow_succ,Matrix.mul_apply]
    have prior (k : Fin n) : (shift n ^ i) 0 k = if k=⟨i,prevlt⟩ then 1 else 0 := ih k prevlt
    simp only [prior,ite_mul,one_mul,zero_mul,Finset.sum_ite_eq',Finset.mem_univ,ite_true]
    exact shift_unwrapped ⟨i,prevlt⟩ j hi

/-- Read a binary word as the first row of its signed circulant. -/
def wordPolynomial (c : Fin n → ℚ) : ℚ[X] := ∑ i, monomial i.val (c i)

private theorem first_word (c : Fin n → ℚ) :
    aeval (shift n) (wordPolynomial c) 0=c := by
  funext j
  simp only [wordPolynomial,map_sum,aeval_monomial,Algebra.algebraMap_eq_smul_one,Matrix.smul_mul,
    one_mul,Matrix.sum_apply,Matrix.smul_apply,smul_eq_mul,first_power,mul_ite,mul_one,mul_zero,
    Finset.sum_ite_eq,Finset.mem_univ,ite_true]

private theorem comm_word (p : ℚ[X]) : Commute (shift n) (aeval (shift n) p) := by
  simpa using (Commute.all X p).map (aeval (shift n) : ℚ[X] →ₐ[ℚ] Matrix (Fin n) (Fin n) ℚ)

/-- A square commuting with the signed shift is determined by its first row.
The polynomial has those row entries as its literal coefficients. -/
theorem eq_aeval_first_row (M : Matrix (Fin n) (Fin n) ℚ) (h : Commute (shift n) M) :
    M=aeval (shift n) (wordPolynomial (M 0)) := by
  ext i j
  have rowEq : M i=aeval (shift n) (wordPolynomial (M 0)) i := by
    rw [rows M h i,rows _ (comm_word _) i,first_word]
  exact congrFun rowEq j

private theorem comm_transpose_word (p : ℚ[X]) : Commute (shift n) (aeval (shift n) p).transpose := by
  obtain ⟨g,hg⟩ := transpose_in_range (shift n) (shift_orthogonal n)
  rw [PeriodicBlockSubstitution.transpose_eval,hg,←aeval_comp]
  exact comm_word _

private theorem shifted_signs (a : Fin n → ℚ) (ha : ∀ i, a i=1 ∨ a i= -1) (k : ℕ) :
    ∀ i, negashift^[k] a i=1 ∨ negashift^[k] a i= -1 := by
  induction k with
  | zero => exact ha
  | succ k ih =>
    intro i
    rw [Function.iterate_succ_apply',negashift]
    rcases ih (prev i) with he|he <;> by_cases hi : i.val=0 <;> simp [he,hi]

/-- The data consist of two finite sign words and their negaperiodic correlations. -/
structure NGWords (n : ℕ) [NeZero n] where
  a : Fin n → ℚ
  b : Fin n → ℚ
  a_sign : ∀ i, a i=1 ∨ a i= -1
  b_sign : ∀ i, b i=1 ∨ b i= -1
  corr : ∀ d : Fin n, (∑ j, a j * negashift^[d.val] a j) +
    (∑ j, b j * negashift^[d.val] b j) = if d=0 then (2*(n:ℚ)) else 0

def NGWords.toPair (d : NGWords n) : NGPair n := by
  let A := aeval (shift n) (wordPolynomial d.a)
  let B := aeval (shift n) (wordPolynomial d.b)
  have row (c : Fin n → ℚ) (i : Fin n) :
      aeval (shift n) (wordPolynomial c) i=negashift^[i.val] c := by
    rw [rows _ (comm_word _) i,first_word]
  refine ⟨wordPolynomial d.a,wordPolynomial d.b,?_,?_,?_⟩
  · intro i j
    rw [row]
    exact shifted_signs _ d.a_sign _ _
  · intro i j
    rw [row]
    exact shifted_signs _ d.b_sign _ _
  · let G := A*A.transpose+B*B.transpose
    let T : Matrix (Fin n) (Fin n) ℚ := (2*(n:ℚ)) • 1
    have cg : Commute (shift n) G := ((comm_word _).mul_right (comm_transpose_word _)).add_right
      ((comm_word _).mul_right (comm_transpose_word _))
    have ct : Commute (shift n) T := by show shift n*T=T*shift n; simp [T]
    have zero : G 0=T 0 := by
      funext j
      change (∑ k, A 0 k * A j k) + (∑ k, B 0 k * B j k)=T 0 j
      simpa only [A,B,row,Fin.val_zero,Function.iterate_zero_apply,T,Matrix.smul_apply,
        smul_eq_mul,Matrix.one_apply,eq_comm (a:=(0:Fin n)),mul_ite,mul_one,mul_zero]
        using d.corr j
    change G=T
    ext i j
    exact congrFun ((rows G cg i).trans ((congrArg (negashift^[i.val]) zero).trans
      (rows T ct i).symm)) j

/-- Published second Paley series, stated using sign words and scalar sums.
Here s>0 and q=4s−1 is any prime power. -/
def ClassicalWordNG : Prop := ∀ (s : ℕ) [NeZero s], IsPrimePow (4*s-1) →
  Nonempty (NGWords (2*s))

theorem classicalNG_of_words (words : ClassicalWordNG) : ClassicalNG := by
  intro q hq res
  letI : NeZero ((q+1)/4) := ⟨by omega⟩
  have hp : IsPrimePow (4*((q+1)/4)-1) := by
    rwa [show 4*((q+1)/4)-1=q by omega]
  exact (words ((q+1)/4) hp).map NGWords.toPair

/-- Neither classical input supplies a matrix: the t-system and the two
negaperiodic words construct the real square at the stated order. -/
theorem G_t_from_words (words : ClassicalWordNG) {t q : ℕ} [NeZero t]
    (pp : IsPrimePow q) (res : q%4=3) (b : Fin 4 → ZMod t → ℚ)
    (corr : ∀ s, (∑ i, ∑ x, b i x*b i (x+s))=if s=0 then (t:ℚ) else 0)
    (partition : ∀ x, ∃ k, (b k x=1 ∨ b k x= -1) ∧ ∀ l, l≠k → b l x=0) :
    HadamardExists (t*(q+1)) :=
  G_t (classicalNG_of_words words) pp res b corr partition

/-- Six-letter example. The two minus signs occur at positions three and four,
respectively. Lean checks every letter and every negaperiodic shift. -/
def sixLetterPair : NGWords 6 where
  a := fun j => if j=3 then -1 else 1
  b := fun j => if j=4 then -1 else 1
  a_sign := by decide +kernel
  b_sign := by decide +kernel
  corr := by decide +kernel

theorem twelve_times_t {t : ℕ} [NeZero t] (b : Fin 4 → ZMod t → ℚ)
    (corr : ∀ s, (∑ i, ∑ x, b i x*b i (x+s))=if s=0 then (t:ℚ) else 0)
    (partition : ∀ x, ∃ k, (b k x=1 ∨ b k x= -1) ∧ ∀ l, l≠k → b l x=0) :
    HadamardExists (t*12) :=
  G_t_of_pair (q:=11) (by decide) sixLetterPair.toPair b corr partition

end
end ButsonTowers.DensityNegacyclic
