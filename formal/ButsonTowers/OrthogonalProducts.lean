import ButsonTowers.Existence
import Mathlib.Tactic

/-! The orthogonal pair from a pair of Hadamard matrices, as in Section 2
of de Launey, *A product for twelve Hadamard matrices*. -/
namespace ButsonTowers.OrthogonalProducts
open scoped Kronecker
variable {ι κ u v : Type} [Fintype ι] [Fintype κ] [Fintype u] [Fintype v]
  [DecidableEq ι] [DecidableEq κ] [DecidableEq u] [DecidableEq v]

structure Pair (ι : Type) [Fintype ι] [DecidableEq ι] where
  A : Matrix ι ι ℚ
  B : Matrix ι ι ℚ
  signA : IsSignMatrix A
  signB : IsSignMatrix B
  cross : A*B.transpose=0
  norm : A*A.transpose+B*B.transpose=(2*(Fintype.card ι:ℚ)) • 1

private def combined (H J : Matrix ι u ℚ) (K L : Matrix v κ ℚ) :=
  (1/2:ℚ) • ((H+J) ⊗ₖ K + (H-J) ⊗ₖ L)

omit [Fintype ι] [Fintype κ] [Fintype u] [Fintype v]
  [DecidableEq ι] [DecidableEq κ] [DecidableEq u] [DecidableEq v] in
private theorem transpose_tensor (M : Matrix ι u ℚ) (N : Matrix v κ ℚ) :
    (M ⊗ₖ N).transpose = M.transpose ⊗ₖ N.transpose := rfl

omit [Fintype ι] [Fintype κ] [Fintype u] [Fintype v]
  [DecidableEq ι] [DecidableEq κ] [DecidableEq u] [DecidableEq v] in
private theorem combined_sign (H J : Matrix ι u ℚ) (K L : Matrix v κ ℚ)
    (hH : ∀ i j, H i j=1 ∨ H i j= -1) (hJ : ∀ i j, J i j=1 ∨ J i j= -1)
    (hK : ∀ i j, K i j=1 ∨ K i j= -1) (hL : ∀ i j, L i j=1 ∨ L i j= -1)
    (i j) : combined H J K L i j=1 ∨ combined H J K L i j= -1 := by
  obtain ⟨r,s⟩ := i
  obtain ⟨t,w⟩ := j
  change (1/2:ℚ)*((H r t+J r t)*K s w+(H r t-J r t)*L s w)=1 ∨
    (1/2:ℚ)*((H r t+J r t)*K s w+(H r t-J r t)*L s w)= -1
  rcases hH r t with h|h <;> rcases hJ r t with j|j <;>
    rcases hK s w with k|k <;> rcases hL s w with l|l <;> norm_num [h,j,k,l]

private theorem block_gram (A B X Y : Matrix ι u ℚ) (C D U V : Matrix v κ ℚ) :
    (A ⊗ₖ C+B ⊗ₖ D)*(X ⊗ₖ U+Y ⊗ₖ V).transpose =
      ((A*X.transpose) ⊗ₖ (C*U.transpose)+(A*Y.transpose) ⊗ₖ (C*V.transpose))+
      ((B*X.transpose) ⊗ₖ (D*U.transpose)+(B*Y.transpose) ⊗ₖ (D*V.transpose)) := by
  rw [Matrix.transpose_add, transpose_tensor, transpose_tensor, Matrix.add_mul,
    Matrix.mul_add, Matrix.mul_add]
  simp only [← Matrix.mul_kronecker_mul]

private theorem combined_cross (H J P R : Matrix ι u ℚ) (K L U V : Matrix v κ ℚ)
    (hKU : K*U.transpose=0) (hKV : K*V.transpose=0)
    (hLU : L*U.transpose=0) (hLV : L*V.transpose=0) :
    combined H J K L * (combined P R U V).transpose=0 := by
  simp only [combined, Matrix.transpose_smul, Matrix.smul_mul, Matrix.mul_smul, block_gram,
    hKU,hKV,hLU,hLV, Matrix.kronecker_zero, add_zero, smul_zero]

private theorem combined_norm (H J : Matrix ι u ℚ) (K L : Matrix v κ ℚ) (s : ℚ)
    (hK : K*K.transpose=s • 1) (hL : L*L.transpose=s • 1)
    (hKL : K*L.transpose=0) (hLK : L*K.transpose=0) :
    combined H J K L * (combined H J K L).transpose =
      (s/2) • ((H*H.transpose+J*J.transpose) ⊗ₖ (1:Matrix v v ℚ)) := by
  simp only [combined, Matrix.transpose_smul, Matrix.smul_mul, Matrix.mul_smul, block_gram,
    hK,hL,hKL,hLK, Matrix.kronecker_zero, add_zero, zero_add, Matrix.kronecker_smul]
  rw [← smul_add, ← Matrix.add_kronecker]
  have halg : (H+J)*(H+J).transpose+(H-J)*(H-J).transpose =
      (2:ℚ) • (H*H.transpose+J*J.transpose) := by
    simp only [Matrix.transpose_add, Matrix.transpose_sub, Matrix.add_mul, Matrix.mul_add, Matrix.sub_mul, Matrix.mul_sub]
    module
  rw [halg, Matrix.smul_kronecker]
  simp only [smul_smul]
  congr 1
  ring

/-- Split the first input into four column blocks and the second into four
row blocks. Their selections produce a sign-matrix orthogonal pair. -/
theorem pair_of_hadamards {a b : ℕ} (h : HadamardExists (4*a)) (k : HadamardExists (4*b)) :
    Nonempty (Pair (Fin (4*a*b))) := by
  classical
  obtain ⟨h0, hh⟩ := h
  obtain ⟨k0, hk⟩ := k
  let e := (Fintype.equivFinOfCardEq (show Fintype.card (Fin 4 × Fin a)=4*a by simp))
  let f := (Fintype.equivFinOfCardEq (show Fintype.card (Fin 4 × Fin b)=4*b by simp))
  let H := h0.submatrix e e
  let K := k0.submatrix f f
  have hH : IsHadamard H := hadamard_reindex h0 e hh
  have hK : IsHadamard K := hadamard_reindex k0 f hk
  let P (r : Fin 4) : Matrix (Fin 4 × Fin a) (Fin a) ℚ := fun i j => H i (r,j)
  let R (r : Fin 4) : Matrix (Fin b) (Fin 4 × Fin b) ℚ := fun i j => K (r,i) j
  have hnP : ∑ r, P r*(P r).transpose = (4*(a:ℚ)) • 1 := by
    ext i j
    have he := congrArg (fun T : Matrix (Fin 4 × Fin a) (Fin 4 × Fin a) ℚ => T i j) hH.2.2
    simpa [Matrix.sum_apply, Matrix.mul_apply, Matrix.transpose_apply, Fintype.sum_prod_type,
      P] using he
  have hnR (r t : Fin 4) : R r*(R t).transpose =
      if r=t then (4*(b:ℚ)) • (1:Matrix (Fin b) (Fin b) ℚ) else 0 := by
    ext i j
    have he := congrArg (fun T : Matrix (Fin 4 × Fin b) (Fin 4 × Fin b) ℚ => T (r,i) (t,j)) hK.2.2
    by_cases hrt : r=t <;> simpa [Matrix.mul_apply, Matrix.transpose_apply,
      Matrix.smul_apply, Matrix.one_apply, R, hrt, Prod.ext_iff] using he
  let X := combined (P 0) (P 1) (R 0) (R 1)
  let Y := combined (P 2) (P 3) (R 2) (R 3)
  have signP (r : Fin 4) (i j) : P r i j=1 ∨ P r i j= -1 := hH.2.1 i (r,j)
  have signR (r : Fin 4) (i j) : R r i j=1 ∨ R r i j= -1 := hK.2.1 (r,i) j
  have cross : X*Y.transpose=0 := by
    apply combined_cross <;> rw [hnR, if_neg (by decide)]
  have norm : X*X.transpose+Y*Y.transpose =
      (8*(a:ℚ)*b) • (1:Matrix ((Fin 4 × Fin a) × Fin b) _ ℚ) := by
    have hX := combined_norm (P 0) (P 1) (R 0) (R 1) (4*(b:ℚ))
      (by simp [hnR]) (by simp [hnR]) (by rw [hnR, if_neg (by decide)]) (by rw [hnR, if_neg (by decide)])
    have hY := combined_norm (P 2) (P 3) (R 2) (R 3) (4*(b:ℚ))
      (by simp [hnR]) (by simp [hnR]) (by rw [hnR, if_neg (by decide)]) (by rw [hnR, if_neg (by decide)])
    change combined _ _ _ _ * _ + combined _ _ _ _ * _ = _
    rw [hX,hY, ← smul_add, ← Matrix.add_kronecker]
    have hsum : P 0*(P 0).transpose+P 1*(P 1).transpose+
        (P 2*(P 2).transpose+P 3*(P 3).transpose) = (4*(a:ℚ)) • 1 := by
      simpa [Fin.sum_univ_four, add_assoc] using hnP
    rw [hsum, Matrix.smul_kronecker, Matrix.one_kronecker_one, smul_smul]
    congr 1
    ring
  let row := (Fintype.equivFinOfCardEq (show Fintype.card ((Fin 4 × Fin a) × Fin b)=4*a*b by simp)).symm
  let col := (Fintype.equivFinOfCardEq (show Fintype.card (Fin a × (Fin 4 × Fin b))=4*a*b by
    simp; ring)).symm
  refine ⟨⟨X.submatrix row col, Y.submatrix row col,
    fun i j => combined_sign _ _ _ _ (signP 0) (signP 1) (signR 0) (signR 1) _ _,
    fun i j => combined_sign _ _ _ _ (signP 2) (signP 3) (signR 2) (signR 3) _ _, ?_, ?_⟩⟩
  · change X.submatrix row col * Y.transpose.submatrix col row = _
    rw [Matrix.submatrix_mul_equiv, cross]
    rfl
  · change X.submatrix row col * X.transpose.submatrix col row +
        Y.submatrix row col * Y.transpose.submatrix col row = _
    rw [Matrix.submatrix_mul_equiv,Matrix.submatrix_mul_equiv]
    change (X*X.transpose+Y*Y.transpose).submatrix row row = _
    rw [norm]
    ext i j
    simp [Matrix.submatrix_apply, Matrix.smul_apply, Matrix.one_apply]
    split <;> ring

private theorem reverse_cross (s : Pair ι) : s.B*s.A.transpose=0 := by
  simpa only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.transpose_zero]
    using congrArg Matrix.transpose s.cross

theorem binary {a b : ℕ} (ha : 0<a) (hb : 0<b)
    (h : HadamardExists (4*a)) (k : HadamardExists (4*b)) : HadamardExists (8*a*b) := by
  classical
  obtain ⟨s⟩ := pair_of_hadamards h k
  have hn : 0<4*a*b := by positivity
  letI : NeZero (4*a*b) := ⟨hn.ne'⟩
  let H := Matrix.fromBlocks s.A s.B s.B s.A
  apply hadamard_exists_of_card H
  · refine ⟨Fintype.card_pos, ?_, ?_⟩
    · rintro (i|i) (j|j)
      exacts [s.signA i j,s.signB i j,s.signB i j,s.signA i j]
    · dsimp only [H]
      rw [Matrix.fromBlocks_transpose, Matrix.fromBlocks_multiply, ← Matrix.fromBlocks_one,
          Matrix.fromBlocks_smul]
      have hn' := s.norm
      rw [s.cross, reverse_cross, add_zero, add_comm (s.B * s.B.transpose), hn']
      simp [two_mul]
  · simp; ring

/-- Two independent orthogonal pairs give a Hadamard matrix with no extra
factor of two. Half the sum and half the difference of the second pair
have disjoint supports and equal row Gram matrices. -/
theorem four {a b c d : ℕ} (ha : 0<a) (hb : 0<b) (hc : 0<c) (hd : 0<d)
    (h : HadamardExists (4*a)) (k : HadamardExists (4*b))
    (l : HadamardExists (4*c)) (m : HadamardExists (4*d)) : HadamardExists (16*a*b*c*d) := by
  classical
  obtain ⟨s⟩ := pair_of_hadamards h k
  obtain ⟨t⟩ := pair_of_hadamards l m
  have ns : 0<4*a*b := by positivity
  have nt : 0<4*c*d := by positivity
  letI : NeZero (4*a*b) := ⟨ns.ne'⟩
  letI : NeZero (4*c*d) := ⟨nt.ne'⟩
  let H := combined t.A t.B s.A s.B
  apply hadamard_exists_of_card H
  · refine ⟨Fintype.card_pos, combined_sign _ _ _ _ t.signA t.signB s.signA s.signB, ?_⟩
    let W := (1/2:ℚ) • (t.A+t.B)
    let Z := (1/2:ℚ) • (t.A-t.B)
    have hH : H=W ⊗ₖ s.A+Z ⊗ₖ s.B := by
      dsimp only [H,W,Z,combined]
      rw [smul_add, Matrix.smul_kronecker, Matrix.smul_kronecker]
    rw [hH]
    have hp : (t.A+t.B)*(t.A+t.B).transpose=(2*(Fintype.card (Fin (4*c*d)):ℚ)) • 1 := by
      simpa only [Matrix.transpose_add, add_mul, mul_add, t.cross, reverse_cross,
        add_zero, zero_add] using t.norm
    have hm : (t.A-t.B)*(t.A-t.B).transpose=(2*(Fintype.card (Fin (4*c*d)):ℚ)) • 1 := by
      simpa only [Matrix.transpose_sub, sub_mul, mul_sub, t.cross, reverse_cross,
        sub_zero, zero_sub, sub_neg_eq_add] using t.norm
    have wnorm : W*W.transpose=((Fintype.card (Fin (4*c*d)):ℚ)/2) • 1 := by
      change ((1/2:ℚ) • (t.A+t.B)) * ((1/2:ℚ) • (t.A+t.B)).transpose=_
      rw [Matrix.transpose_smul, Matrix.smul_mul, Matrix.mul_smul, hp, smul_smul, smul_smul]
      congr 1; ring
    have znorm : Z*Z.transpose=((Fintype.card (Fin (4*c*d)):ℚ)/2) • 1 := by
      change ((1/2:ℚ) • (t.A-t.B)) * ((1/2:ℚ) • (t.A-t.B)).transpose=_
      rw [Matrix.transpose_smul, Matrix.smul_mul, Matrix.mul_smul, hm, smul_smul, smul_smul]
      congr 1; ring
    simp only [block_gram, s.cross, reverse_cross, Matrix.kronecker_zero, add_zero, zero_add, wnorm, znorm,
      Matrix.smul_kronecker]
    rw [← smul_add, ← Matrix.kronecker_add, s.norm, Matrix.kronecker_smul,
      Matrix.one_kronecker_one, smul_smul]
    simp; ring
  · simp; ring

end ButsonTowers.OrthogonalProducts
