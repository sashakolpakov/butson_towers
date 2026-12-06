import ButsonTowers.DensityNegacyclicWords

namespace ButsonTowers.DensityNegacyclic
noncomputable section
open Polynomial

/-- The published conference normal form supplies a signed row and column
equivalence to a zero-diagonal polynomial in the signed cyclic shift. -/
structure ConferenceNormalForm (s : ℕ) {ι : Type} (C : Matrix ι ι ℚ) where
  row : Fin (2*(2*s)) ≃ ι
  col : Fin (2*(2*s)) ≃ ι
  a : Fin (2*(2*s)) → ℚ
  b : Fin (2*(2*s)) → ℚ
  a_sign : ∀i,a i=1 ∨ a i= -1
  b_sign : ∀i,b i=1 ∨ b i= -1
  p : ℚ[X]
  eqn : ∀i j, aeval (shift (2*(2*s))) p i j=a i*b j*C (row i) (col j)
  diag : ∀i, aeval (shift (2*(2*s))) p i i=0

namespace ConferenceNormalForm
variable {s : ℕ} {ι : Type} {C : Matrix ι ι ℚ}
private abbrev Ix (s : ℕ) := Fin (2*(2*s))
def d (e : ConferenceNormalForm s C) (i : Ix s) := e.a i*e.b i

theorem same_indices (e : ConferenceNormalForm s C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) : e.row=e.col := by
  ext i
  by_contra ne
  have z := e.eqn i i
  rw [e.diag] at z
  rcases e.a_sign i with ha|ha <;> rcases e.b_sign i with hb|hb <;>
    rcases off _ _ ne with h|h <;> norm_num [ha,hb,h] at z

private abbrev normal (e : ConferenceNormalForm s C) := aeval (shift (2*(2*s))) e.p

private theorem paired (e : ConferenceNormalForm s C) (skew : C.transpose= -C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) {i j : Ix s} (ne : i≠j) :
    normal e i j * normal e j i= -(d e i*d e j) := by
  have flip := congrArg (fun H : Matrix ι ι ℚ => H (e.row i) (e.row j)) skew
  change C (e.row j) (e.row i)= -C (e.row i) (e.row j) at flip
  have pe := e.same_indices off
  rw [show normal e i j=_ from e.eqn i j,show normal e j i=_ from e.eqn j i,← pe,flip]
  rcases off _ _ (e.row.injective.ne ne) with h|h <;> rw [h] <;> dsimp [d] <;> ring

private theorem d_ne (e : ConferenceNormalForm s C) (i) : d e i≠0 := by
  rcases e.a_sign i with a|a <;> rcases e.b_sign i with b|b <;> norm_num [d,a,b]

theorem two_periodic [NeZero s] (e : ConferenceNormalForm s C) (skew : C.transpose= -C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) (i : ℕ) (hi : i+2<2*(2*s)) :
    d e ⟨i+2,hi⟩ = d e ⟨i,by omega⟩ := by
  let u : Ix s := ⟨i,by omega⟩
  let v : Ix s := ⟨i+1,by omega⟩
  let w : Ix s := ⟨i+2,hi⟩
  have cc : Commute (shift (2*(2*s))) (normal e) := by
    simpa using (Commute.all X e.p).map (aeval (shift (2*(2*s))) : ℚ[X] →ₐ[ℚ] Matrix (Ix s) (Ix s) ℚ)
  have uv : u≠v := by simp [u,v,Fin.ext_iff]
  have vw : v≠w := by simp [v,w,Fin.ext_iff]
  have up : normal e v w=normal e u v := interior_shift _ cc u v (by dsimp [u]; omega) (by dsimp [v]; omega)
  have down : normal e w v=normal e v u := interior_shift _ cc v u (by dsimp [v]; omega) (by dsimp [u]; omega)
  have pair := e.paired skew off vw
  rw [up,down,e.paired skew off uv] at pair
  change d e w=d e u
  apply mul_left_cancel₀ (e.d_ne v)
  linarith only [pair,mul_comm (d e u) (d e v)]

theorem d_on_parity [NeZero s] (e : ConferenceNormalForm s C) (skew : C.transpose= -C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) (v : Fin 2) (j : Fin (2*s)) :
    d e (parity (2*s) (v,j))=d e (parity (2*s) (v,0)) := by
  obtain ⟨j,lt⟩ := j
  induction j with
  | zero => rfl
  | succ j ih =>
    let t := v.val+2*j
    have h1 := v.isLt
    have h : t+2<2*(2*s) := by dsimp [t]; omega
    have ind := ih (by omega)
    have prior : (⟨t,by omega⟩:Ix s) = parity (2*s) (v,⟨j,by omega⟩) := by apply Fin.ext; rfl
    have new : (⟨t+2,h⟩:Ix s) = parity (2*s) (v,⟨j+1,lt⟩) := by
      apply Fin.ext; rw [parity_val]; dsimp [t]; omega
    rw [←new,e.two_periodic skew off t h,prior]; exact ind

variable [Fintype ι] [DecidableEq ι]

/-- Apply the literal monomial equivalence of the conference matrix to the
Hadamard square. The identity becomes the diagonal of paired signs. -/
def transformed (e : ConferenceNormalForm s C) : Matrix (Ix s) (Ix s) ℚ := normal e+Matrix.diagonal e.d

omit [Fintype ι] in
theorem transformed_entry (e : ConferenceNormalForm s C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) (i j : Ix s) :
    transformed e i j = e.a i*e.b j*(1+C) (e.row i) (e.col j) := by
  have same := e.same_indices off
  change normal e i j+Matrix.diagonal e.d i j=_
  rw [show normal e i j=_ from e.eqn i j,←same]
  by_cases h : i=j <;> simp [h,d,e.row.injective.eq_iff]
  ring

private theorem diag_square (f : Ix s → ℚ) (hf : ∀i,f i=1 ∨ f i= -1) :
    Matrix.diagonal f*(Matrix.diagonal f).transpose=1 := by
  rw [Matrix.diagonal_transpose,Matrix.diagonal_mul_diagonal]
  have eq : (fun i => f i*f i)=fun _ : Ix s => (1:ℚ) := by
    funext i; rcases hf i with h|h <;> norm_num [h]
  rw [eq,Matrix.diagonal_one]

theorem transformed_hadamard (e : ConferenceNormalForm s C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) (had : IsHadamard (1+C)) :
    IsHadamard (transformed e) := by
  let H := (1+C).submatrix e.row e.row
  have hh : IsHadamard H := hadamard_reindex _ e.row had
  let D := Matrix.diagonal e.a
  let E := Matrix.diagonal e.b
  have ht : transformed e=D*H*E := by
    ext i j
    rw [e.transformed_entry off,Matrix.mul_diagonal,Matrix.diagonal_mul,←e.same_indices off]
    change _ = e.a i*((1+C) (e.row i) (e.row j))*e.b j
    ring
  refine ⟨hh.1,?_,?_⟩
  · intro i j
    rw [e.transformed_entry off]; rcases had.2.1 (e.row i) (e.col j) with h|h <;>
      rcases e.a_sign i with a|a <;> rcases e.b_sign j with b|b <;> norm_num [a,b,h]
  · rw [ht,Matrix.transpose_mul,Matrix.transpose_mul]
    calc
      _ = D*((H*(E*E.transpose))*H.transpose)*D.transpose := by noncomm_ring
      _ = _ := by rw [diag_square _ e.b_sign,Matrix.mul_one,hh.2.2,Matrix.mul_smul,
        Matrix.mul_one,Matrix.smul_mul,diag_square _ e.a_sign]

/-- The first split gives four negacyclic blocks of width 2s, and keeps the
signed equivalent Hadamard matrix as the full array. -/
def toTwoN [NeZero s] (e : ConferenceNormalForm s C) (skew : C.transpose= -C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) (had : IsHadamard (1+C)) : TwoN s where
  H := e.transformed.submatrix (parity (2*s)) (parity (2*s))
  gram := hadamard_reindex _ _ (e.transformed_hadamard off had)
  polynomials i j := by
    obtain ⟨f,hf⟩ := parity_polynomial (2*s) e.p i j
    let δ := if i=j then e.d (parity (2*s) (i,0)) else 0
    refine ⟨f+Polynomial.C δ,?_⟩
    ext x y
    have xy := congrArg (fun H : Matrix (Fin (2*s)) (Fin (2*s)) ℚ => H x y) hf
    change normal e (parity _ (i,x)) (parity _ (j,y)) = aeval (shift (2*s)) f x y at xy
    rw [map_add,Polynomial.aeval_C,Algebra.algebraMap_eq_smul_one]
    change normal e (parity _ (i,x)) (parity _ (j,y))+
      Matrix.diagonal e.d (parity _ (i,x)) (parity _ (j,y)) = _+_
    rw [xy]
    congr 1
    by_cases h : i=j <;> by_cases hxy : x=y <;>
      simp [δ,h,hxy,e.d_on_parity skew off]

/-- The polynomial blocks in the actual 4-by-4 decomposition of the signed
equivalent Hadamard matrix. -/
theorem sixteen_polynomials [NeZero s] (e : ConferenceNormalForm s C) (skew : C.transpose= -C)
    (off : ∀i j, i≠j → C i j=1 ∨ C i j= -1) (had : IsHadamard (1+C)) (i j : Fin 4) :
    ∃ f : ℚ[X], (fun x y => (e.toTwoN skew off had).H (fourIndex s (i,x)) (fourIndex s (j,y))) =
      aeval (shift s) f := by
  let t := e.toTwoN skew off had
  let role := (finProdFinEquiv : Fin 2 × Fin 2 ≃ Fin (2*2)).symm
  obtain ⟨p,hp⟩ := t.polynomials (role i).1 (role j).1
  obtain ⟨f,hf⟩ := parity_polynomial s p (role i).2 (role j).2
  refine ⟨f,?_⟩
  ext x y
  have eq := congrArg
    (fun M : Matrix (Fin (2*s)) (Fin (2*s)) ℚ =>
      M (parity s ((role i).2,x)) (parity s ((role j).2,y))) hp
  exact eq.trans (congrArg (fun M : Matrix (Fin s) (Fin s) ℚ => M x y) hf)

end ConferenceNormalForm
end
end ButsonTowers.DensityNegacyclic
