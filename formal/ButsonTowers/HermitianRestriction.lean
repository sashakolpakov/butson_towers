import ButsonTowers.TraceTowers
import Mathlib.RingTheory.Trace.Basic

namespace ButsonTowers.HermitianRestriction
open Module
open scoped BigOperators
noncomputable section

variable {K L : Type*} [CommRing K] [CommRing L] [StarRing K] [StarRing L]
    [Algebra K L] [StarModule K L]
variable {ι n : Type*} [Fintype ι] [DecidableEq ι] [Fintype n] [DecidableEq n]

/-- The full input matrix E is retained, including its off-diagonal terms. -/
def form (b : Basis ι K L) (τ : L →ₗ[K] K) (E : Matrix n n L) :
    Matrix (n×ι) (n×ι) K := fun i j => τ (star (b i.2)*E i.1 j.1*b j.2)

def action (b : Basis ι K L) (T : Matrix n n L) : Matrix (n×ι) (n×ι) K :=
  fun i j => Algebra.leftMulMatrix b (T i.1 j.1) i.2 j.2

private theorem coefficient_right (b : Basis ι K L) (τ : L →ₗ[K] K) (z y : L) :
    (∑i, τ (z*b i)*b.repr y i) = τ (z*y) := by
  calc
    _ = τ (z*(∑i,b.repr y i • b i)) := by
      simp only [Finset.mul_sum,mul_smul_comm,map_sum,map_smul,smul_eq_mul]
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by rw [b.sum_repr]

private theorem coefficient_left (b : Basis ι K L) (τ : L →ₗ[K] K) (x z : L) :
    (∑i, star (b.repr x i)*τ (star (b i)*z))=τ (star x*z) := by
  calc
    _ = τ (star (∑i,b.repr x i • b i)*z) := by
      simp only [star_sum,star_smul,Finset.sum_mul,smul_mul_assoc,map_sum,map_smul,smul_eq_mul]
    _ = _ := by rw [b.sum_repr]

theorem multiply_right (b : Basis ι K L) (τ : L →ₗ[K] K) (E T : Matrix n n L) :
    form b τ E*action b T=form b τ (E*T) := by
  ext ⟨i,c⟩ ⟨j,d⟩
  simp only [form,action,Matrix.mul_apply,Fintype.sum_prod_type,
    Algebra.leftMulMatrix_eq_repr_mul,coefficient_right,Finset.mul_sum,Finset.sum_mul,map_sum]
  simp [mul_assoc]

theorem multiply_left (b : Basis ι K L) (τ : L →ₗ[K] K) (T E : Matrix n n L) :
    (action b T).conjTranspose*form b τ E=form b τ (T.conjTranspose*E) := by
  ext ⟨i,c⟩ ⟨j,d⟩
  simp only [form,action,Matrix.mul_apply,Matrix.conjTranspose_apply,Fintype.sum_prod_type,
    Algebra.leftMulMatrix_eq_repr_mul,Finset.mul_sum,Finset.sum_mul,map_sum]
  apply Finset.sum_congr rfl
  intro k _
  simp only [mul_assoc,coefficient_left,star_mul]

/-- Column Gram transport for any incoming form and any K-linear functional.
Neither the action nor the transferred form is assumed invertible. -/
theorem full_gram (b : Basis ι K L) (τ : L →ₗ[K] K) (T E : Matrix n n L) (w : K)
    (h : T.conjTranspose*E*T = w • E) :
    (action b T).conjTranspose*form b τ E*action b T=w • form b τ E := by
  rw [multiply_left,multiply_right,h]
  ext i j
  simp [form,Matrix.smul_apply,mul_smul_comm,smul_mul_assoc]

/-- Trace commutes with the involutions on the extension and base. -/
theorem trace_star (x : L) : Algebra.trace K L (star x)=star (Algebra.trace K L x) := by
  let eK : K ≃+* K := starRingAut
  let eL : L ≃+* L := starRingAut
  have intertwine : RingHom.comp (algebraMap K L) eK.toRingHom =
      RingHom.comp eL.toRingHom (algebraMap K L) := by
    ext r
    exact algebraMap_star_comm r
  have h := Algebra.trace_eq_of_equiv_equiv eK eL intertwine x
  exact (eK.eq_symm_apply.mp h).symm

theorem form_hermitian (b : Basis ι K L) (τ : L →ₗ[K] K)
    (hτ : ∀x,τ (star x)=star (τ x)) {E : Matrix n n L} (hE : E.conjTranspose=E) :
    (form b τ E).conjTranspose=form b τ E := by
  ext ⟨i,c⟩ ⟨j,d⟩
  have h := congrArg (fun M : Matrix n n L=>M i j) hE
  change star (E j i)=E i j at h
  simp only [Matrix.conjTranspose_apply,form,←hτ,star_mul,star_star,h]
  congr 1
  ring

theorem full_trace_gram (b : Basis ι K L) (T E : Matrix n n L) (w : K)
    (herm : E.conjTranspose=E) (h : T.conjTranspose*E*T = w • E) :
    (form b (Algebra.trace K L) E).conjTranspose=form b (Algebra.trace K L) E ∧
    (action b T).conjTranspose*form b (Algebra.trace K L) E*action b T=
      w • form b (Algebra.trace K L) E :=
  ⟨form_hermitian b _ trace_star herm,full_gram b _ T E w h⟩

/-- The transferred form evaluates on coordinate columns exactly as the
functional of the original L-valued Hermitian pairing. -/
theorem coordinate_pairing (b : Basis ι K L) (τ : L →ₗ[K] K) (E : Matrix n n L)
    (x y : n×ι → K) :
    (∑ i,∑ j,star (x i)*form b τ E i j*y j) =
      τ (∑ i,∑ j, star (∑c,x (i,c) • b c)*E i j*(∑d,y (j,d) • b d)) := by
  classical
  simp only [Fintype.sum_prod_type,form,star_sum,star_smul,Finset.sum_mul,Finset.mul_sum,
    smul_mul_assoc,mul_smul_comm,map_sum,map_smul,smul_eq_mul,mul_assoc]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro c _
  apply Finset.sum_congr rfl
  intro d _
  simp [mul_assoc,mul_comm,mul_left_comm]

/-- Explicit weighted functionals, including sums of component traces,
compose through a tower by applying the two linear maps in succession. -/
theorem weighted_tower_entries {κ : Type*} [Fintype κ]
    [Algebra ℚ K] [Algebra ℚ L] [IsScalarTower ℚ K L]
    (b : Basis κ ℚ K) (c : Basis ι K L) (τ : K →ₗ[ℚ] ℚ) (σ : L →ₗ[K] K)
    (E : Matrix n n L) (i j : n) (k l : ι) (a d : κ) :
    form b τ (form c σ E) ((i,k),a) ((j,l),d)=
      form (b.smulTower c) (τ.comp (σ.restrictScalars ℚ)) E (i,(a,k)) (j,(d,l)) := by
  unfold form
  simp only [Basis.smulTower_apply,star_smul,smul_mul_assoc,mul_smul_comm,
    LinearMap.comp_apply,LinearMap.restrictScalars_apply,map_smul,smul_eq_mul]
  congr 1
  ring

/-- Two successive restrictions take the same entries as the direct
restriction, in the product basis and with the indicated ordering. -/
theorem tower_entries {κ : Type*} [Fintype κ] [DecidableEq κ]
    [Algebra ℚ K] [Algebra ℚ L] [IsScalarTower ℚ K L] [StarModule ℚ K]
    (b : Basis κ ℚ K) (c : Basis ι K L) (E : Matrix n n L)
    (i j : n) (k l : ι) (a d : κ) :
    form b (Algebra.trace ℚ K) (form c (Algebra.trace K L) E) ((i,k),a) ((j,l),d)=
      form (b.smulTower c) (Algebra.trace ℚ L) E (i,(a,k)) (j,(d,l)) := by
  unfold form
  rw [← Algebra.trace_trace_of_basis b c]
  congr 1
  simp only [Basis.smulTower_apply,star_smul,smul_mul_assoc,mul_smul_comm,map_smul,smul_eq_mul]
  ring

end
end ButsonTowers.HermitianRestriction
