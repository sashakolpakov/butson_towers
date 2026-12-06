import ButsonTowers.DensityNegacyclicBlocks
import Mathlib.LinearAlgebra.FiniteDimensional.Basic

namespace ButsonTowers.DensityNegacyclic
open Polynomial PeriodicBlockSubstitution

/-- A sign negacyclic Golay pair in its matrix formulation. The two
polynomials specify complete signed cyclic matrices; the Gram identity
states their complementarity at every shift. -/
structure NGPair (n : ℕ) where
  p : ℚ[X]
  f : ℚ[X]
  signA : IsSignMatrix (aeval (shift n) p)
  signB : IsSignMatrix (aeval (shift n) f)
  complementary :
    let A := aeval (shift n) p
    let B := aeval (shift n) f
    A*A.transpose+B*B.transpose=(2*(n:ℚ)) • 1

/-- Reversing an orthogonal rational square stays in its polynomial algebra. -/
theorem transpose_in_range {κ : Type} [Fintype κ] [DecidableEq κ] (Q : Matrix κ κ ℚ)
    (orth : Q*Q.transpose=1) : ∃ p : ℚ[X], Q.transpose=aeval Q p := by
  let φ : ℚ[X] →ₐ[ℚ] Matrix κ κ ℚ := aeval Q
  let S := φ.range
  let q : S := ⟨Q,⟨X,aeval_X Q⟩⟩
  have inv := mul_eq_one_comm.mp orth
  have inj : Function.Injective (LinearMap.mulLeft ℚ q) := by
    intro x y eq
    apply Subtype.ext
    have e : Q*(x:Matrix κ κ ℚ)=Q*(y:Matrix κ κ ℚ) :=
      congrArg (fun t : S => (t:Matrix κ κ ℚ)) eq
    have lhs := congrArg (fun T => Q.transpose*T) e
    simpa only [←mul_assoc,inv,one_mul] using lhs
  obtain ⟨v,hv⟩ := (LinearMap.surjective_of_injective inj) 1
  have eq : Q*(v:Matrix κ κ ℚ)=1 := congrArg (fun t : S => (t:Matrix κ κ ℚ)) hv
  have eq' := congrArg (fun T => Q.transpose*T) eq
  have vQ : (v:Matrix κ κ ℚ)=Q.transpose := by
    simpa only [←mul_assoc,inv,one_mul,mul_one] using eq'
  obtain ⟨p,hp⟩ := v.property
  exact ⟨p,vQ.symm.trans hp.symm⟩

private def axes (n : ℕ) : Fin 2 × Fin n ≃ Fin n ⊕ Fin n where
  toFun x := if x.1=0 then Sum.inl x.2 else Sum.inr x.2
  invFun := Sum.elim (fun x => (0,x)) (fun x => (1,x))
  left_inv x := by rcases x with ⟨p,a⟩; fin_cases p <;> simp
  right_inv x := by cases x <;> simp

noncomputable def twoN_of_pair {s : ℕ} [NeZero s] (data : NGPair (2*s)) : TwoN s := by
  let m := 2*s
  let Q := shift m
  let A := aeval Q data.p
  let B := aeval Q data.f
  have closures (p : ℚ[X]) : ∃ f : ℚ[X], (aeval Q p).transpose=aeval Q f := by
    obtain ⟨g,hg⟩ := transpose_in_range Q (shift_orthogonal _)
    exact ⟨p.comp g,by rw [transpose_eval,hg,aeval_comp]⟩
  let ap := (closures data.p).choose
  let bp := (closures data.f).choose
  have apt : (aeval Q data.p).transpose=aeval Q ap := (closures data.p).choose_spec
  have bpt : (aeval Q data.f).transpose=aeval Q bp := (closures data.f).choose_spec
  have comm (f g : ℚ[X]) : Commute (aeval Q f) (aeval Q g) :=
    (Commute.all f g).map (aeval Q : ℚ[X] →ₐ[ℚ] Matrix (Fin m) (Fin m) ℚ)
  have ab : A*B=B*A := (comm _ _).eq
  have na : A.transpose*A=A*A.transpose := by
    change (aeval Q data.p).transpose * aeval Q data.p = aeval Q data.p * (aeval Q data.p).transpose
    rw [apt]
    exact (comm _ _).eq
  have nb : B.transpose*B=B*B.transpose := by
    change (aeval Q data.f).transpose * aeval Q data.f = aeval Q data.f * (aeval Q data.f).transpose
    rw [bpt]
    exact (comm _ _).eq
  let R := Matrix.fromBlocks A B (-B.transpose) A.transpose
  have original : A*A.transpose+B*B.transpose=(2*(m:ℚ)) • 1 := data.complementary
  have hg : R*R.transpose=(2*(m:ℚ)) • 1 := by
    have adj : B.transpose*A.transpose=A.transpose*B.transpose := by
      simpa [Matrix.transpose_mul] using congrArg Matrix.transpose ab
    dsimp only [R]
    rw [Matrix.fromBlocks_transpose,Matrix.fromBlocks_multiply]
    simp only [Matrix.transpose_neg,Matrix.transpose_transpose,mul_neg,neg_mul,neg_neg,
      ab,adj,na,nb,original,neg_add_cancel,add_neg_cancel]
    rw [add_comm (B*B.transpose),original]
    simpa only [Matrix.fromBlocks_smul,smul_zero] using
      congrArg (fun X : Matrix (Fin m ⊕ Fin m) (Fin m ⊕ Fin m) ℚ => (2*(m:ℚ)) • X)
        (Matrix.fromBlocks_one (l:=Fin m) (m:=Fin m) (α:=ℚ))
  have had : IsHadamard R := by
    have mpos : 0<m := Nat.mul_pos (by decide) (NeZero.pos s)
    letI : Nonempty (Fin m) := ⟨⟨0,mpos⟩⟩
    refine ⟨Fintype.card_pos,?_,?_⟩
    · rintro (i|i) (j|j)
      · exact data.signA i j
      · exact data.signB i j
      · change -B j i=1 ∨ -B j i= -1
        rcases data.signB j i with h|h
        · right
          exact congrArg Neg.neg h
        · left
          simpa using congrArg Neg.neg h
      · exact data.signA j i
    · simpa [two_mul] using hg
  let H := R.submatrix (axes m) (axes m)
  refine ⟨H,hadamard_reindex R (axes m) had,?_⟩
  intro i j
  fin_cases i <;> fin_cases j
  · exact ⟨data.p,rfl⟩
  · exact ⟨data.f,rfl⟩
  · refine ⟨-bp,?_⟩
    change -B.transpose=aeval Q (-bp)
    rw [map_neg,←bpt]
  · exact ⟨ap,apt⟩

/-- The external theorem is exactly pair existence at the classical second
Paley lengths. -/
def ClassicalNG : Prop := ∀ q : ℕ, IsPrimePow q → q%4=3 →
  Nonempty (NGPair (2*((q+1)/4)))

theorem four_blocks_of_NG (external : ClassicalNG) {q : ℕ}
    (pp : IsPrimePow q) (res : q%4=3) : Nonempty (Blocks (Fin ((q+1)/4))) := by
  letI : NeZero ((q+1)/4) := ⟨by omega⟩
  exact (external q pp res).map (fun a => four_blocks (twoN_of_pair a))

end ButsonTowers.DensityNegacyclic
