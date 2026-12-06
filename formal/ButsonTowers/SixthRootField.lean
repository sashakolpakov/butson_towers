import ButsonTowers.SixthRootPair
import Mathlib.Algebra.QuadraticAlgebra.Basic
import Mathlib.RingTheory.Trace.Basic
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.LinearAlgebra.Dimension.Free
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.FinCases
import Mathlib.RingTheory.RootsOfUnity.PrimitiveRoots

/-! The field in the sixth-root frame, in coordinates on 1 and ξ = √−3. -/
namespace ButsonTowers.SixthRootField
open Matrix
open scoped Matrix

abbrev K := QuadraticAlgebra ℚ (-3) 0

instance : Fact (∀ r : ℚ, r^2 ≠ -3 + 0*r) :=
  ⟨fun r h => by nlinarith [sq_nonneg r]⟩

def xi : K := ⟨0, 1⟩
def zeta : K := ⟨1/2, 1/2⟩

theorem field_degree : Module.finrank ℚ K = 2 := QuadraticAlgebra.finrank_eq_two _ _

theorem zeta_primitive : IsPrimitiveRoot zeta 6 := by
  have p : zeta^6=1 := by decide +kernel
  refine ⟨p, ?_⟩
  intro l hl
  have localTest : ∀ j : Fin 6, zeta^j.val=1 → j.val=0 := by decide +kernel
  apply Nat.dvd_of_mod_eq_zero
  apply localTest ⟨l%6, Nat.mod_lt _ (by decide)⟩
  calc
    zeta^(l%6) = zeta^(l%6) * (zeta^6)^(l/6) := by rw [p,one_pow,mul_one]
    _ = zeta^l := by rw [← pow_mul, ← pow_add, Nat.mod_add_div]
    _ = 1 := hl

theorem star_zeta : star zeta = 1-zeta := by decide +kernel

theorem star_zeta_eq_inv : star zeta = zeta⁻¹ := by decide +kernel

/-- The complex realization sends ξ to the specified square root i√3. -/
noncomputable def complexEmbedding : K →ₐ[ℚ] ℂ := QuadraticAlgebra.lift
  ⟨Complex.I*(Real.sqrt 3 : ℂ), by
    have hs : (Real.sqrt 3 : ℂ)*(Real.sqrt 3 : ℂ)=3 := by
      exact_mod_cast Real.mul_self_sqrt (by norm_num : (0:ℝ) ≤ 3)
    calc
      _ = (Complex.I * Complex.I)*((Real.sqrt 3:ℂ)*(Real.sqrt 3:ℂ)) := by ring
      _ = _ := by rw [Complex.I_mul_I,hs]; norm_num [Algebra.smul_def]⟩

theorem complex_zeta : complexEmbedding zeta=(1+Complex.I*(Real.sqrt 3:ℂ))/2 := by
  change (1/2:ℚ) • (1:ℂ) + (1/2:ℚ) • (Complex.I*(Real.sqrt 3:ℂ)) = _
  simp [Algebra.smul_def]
  ring

theorem field_trace (z : K) : Algebra.trace ℚ K z = 2*z.re := by
  let b := QuadraticAlgebra.basis (-3:ℚ) 0
  have e0 : b 0 = (1:K) := by apply b.repr.injective; ext i; fin_cases i <;> simp [b] <;> rfl
  have e1 : b 1 = xi := by apply b.repr.injective; ext i; fin_cases i <;> simp [b,xi]
  rw [Algebra.trace_eq_matrix_trace b, Matrix.trace, Fin.sum_univ_two]
  simp [diag,Algebra.leftMulMatrix_eq_repr_mul,e0,e1,b,xi]
  ring

/-- Trace pairing and multiplication in the paper's regular basis (1,ζ). -/
theorem regular_coordinates :
    (fun i j : Fin 2 => Algebra.trace ℚ K (star (![1,zeta] i) * ![1,zeta] j)) =
        !![(2:ℚ),1;1,2] ∧
    (∀ j : Fin 2, zeta * ![1,zeta] j =
      ∑ i : Fin 2, (!![(0:ℚ),-1;1,1] i j) • (![1,zeta] i)) := by
  constructor
  · ext i j; fin_cases i <;> fin_cases j <;> rw [field_trace] <;> decide +kernel
  · intro j; fin_cases j <;> simp only [Fin.sum_univ_two] <;> decide +kernel

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
abbrev Mat (ι : Type*) := Matrix ι ι ℚ

/-- The scalar action sends ξ to the rational matrix S. -/
def representation (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) : K →ₐ[ℚ] Mat ι :=
  QuadraticAlgebra.lift ⟨S, by simpa using hS⟩

theorem representation_apply (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) (z : K) :
    representation S hS z = z.re • 1 + z.im • S := rfl

theorem faithful [Nonempty ι] (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) :
    Function.Injective (representation S hS) := (representation S hS).injective

theorem representation_star (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) (skew : S.transpose= -S)
    (z : K) : representation S hS (star z) = (representation S hS z).transpose := by
  simp [representation_apply, skew]

/-- The two coordinates of s/2 − (t/6)ξ. -/
def hermitian (S : Mat ι) (u v : ι → ℚ) : K :=
  ⟨(u ⬝ᵥ v)/2, -(u ⬝ᵥ (S *ᵥ v))/6⟩

omit [DecidableEq ι] in
theorem hermitian_trace (S : Mat ι) (u v : ι → ℚ) :
    Algebra.trace ℚ K (hermitian S u v) = u ⬝ᵥ v := by rw [field_trace]; dsimp [hermitian]; ring

omit [DecidableEq ι] in
theorem hermitian_symm (S : Mat ι) (skew : S.transpose= -S) (u v : ι → ℚ) :
    hermitian S v u = star (hermitian S u v) := by
  have neg := dotProduct_transpose_mulVec S u v
  rw [skew,neg_mulVec,dotProduct_neg] at neg
  apply QuadraticAlgebra.ext
  · simp [hermitian, dotProduct_comm v u]
  · simp [hermitian]; linarith

theorem hermitian_right (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) (z : K) (u v : ι → ℚ) :
    hermitian S u (representation S hS z *ᵥ v) = z * hermitian S u v := by
  have sq : S *ᵥ S *ᵥ v = (-3:ℚ) • v := by rw [mulVec_mulVec,hS,smul_mulVec,one_mulVec]
  apply QuadraticAlgebra.ext <;>
    simp [hermitian, representation_apply, add_mulVec, smul_mulVec, mulVec_add,
      mulVec_smul, sq, dotProduct_add, dotProduct_smul] <;> ring

theorem hermitian_left (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) (skew : S.transpose= -S)
    (z : K) (u v : ι → ℚ) :
    hermitian S (representation S hS z *ᵥ u) v = star z * hermitian S u v := by
  rw [hermitian_symm S skew v, hermitian_right, star_mul, ← hermitian_symm S skew, mul_comm]

omit [DecidableEq ι] in
theorem hermitian_add (S : Mat ι) (u v w : ι → ℚ) :
    hermitian S u (v+w) = hermitian S u v + hermitian S u w := by
  apply QuadraticAlgebra.ext <;> simp [hermitian, mulVec_add, dotProduct_add] <;> ring

omit [DecidableEq ι] in
theorem hermitian_positive (S : Mat ι) (skew : S.transpose= -S) {u : ι → ℚ} (hu : u ≠ 0) :
    hermitian S u u = algebraMap ℚ K ((u ⬝ᵥ u)/2) ∧ 0 < (u ⬝ᵥ u)/2 := by
  have neg := dotProduct_transpose_mulVec S u u
  rw [skew,neg_mulVec,dotProduct_neg] at neg
  have hz : u ⬝ᵥ S *ᵥ u = 0 := by linarith
  refine ⟨?_, ?_⟩
  · change (⟨(u ⬝ᵥ u)/2, -(u ⬝ᵥ S *ᵥ u)/6⟩ : K) = ⟨(u ⬝ᵥ u)/2,0⟩
    rw [hz]; simp
  · have hn : 0 ≤ u ⬝ᵥ u := Finset.sum_nonneg (fun i _ => mul_self_nonneg (u i))
    exact div_pos (lt_of_le_of_ne hn (Ne.symm ((dotProduct_self_eq_zero (v := u)).not.mpr hu))) (by norm_num)

/-- Vectors carry the field action obtained by applying the represented matrices. -/
@[implicit_reducible] noncomputable def vectorModule (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) : Module K (ι → ℚ) :=
  Module.compHom (ι → ℚ) ((Matrix.toLinAlgEquiv'.toAlgHom.comp (representation S hS)).toRingHom)

theorem vector_dimension (S : Mat ι) (hS : S*S=(-3:ℚ) • 1) :
    letI := vectorModule S hS
    2 * Module.finrank K (ι → ℚ) = Fintype.card ι := by
  letI := vectorModule S hS
  letI : IsScalarTower ℚ K (ι → ℚ) := IsScalarTower.of_algebraMap_smul (fun r v => by
    change (representation S hS (algebraMap ℚ K r)) *ᵥ v = r • v
    rw [(representation S hS).commutes, Algebra.algebraMap_eq_smul_one,smul_mulVec,one_mulVec])
  have h := Module.finrank_mul_finrank ℚ K (ι → ℚ)
  simpa [field_degree] using h

theorem zeta_coordinates (z : K) :
    z = algebraMap ℚ K (z.re-z.im) + (2*z.im) • zeta := by
  change z = (⟨z.re-z.im,0⟩:K) + (2*z.im) • zeta
  apply QuadraticAlgebra.ext <;> simp [zeta] <;> ring

theorem zeta_action (P Q : Mat ι) (d : ℚ) (hd : d ≠ 0)
    (hP : P*P.transpose=d • 1) (hQ : Q*Q.transpose=d • 1)
    (hPQ : P*Q.transpose+Q*P.transpose=d • 1) :
    representation (SixthRootPair.imaginaryAction P Q d)
      (SixthRootPair.imaginaryAction_square P Q d hd hP hQ hPQ) zeta =
      SixthRootPair.action P Q d := by
  rw [representation_apply]
  change (1/2:ℚ) • 1 + (1/2:ℚ) • ((2:ℚ) • SixthRootPair.action P Q d-1) = _
  simp only [smul_sub,smul_smul]
  norm_num

end ButsonTowers.SixthRootField
