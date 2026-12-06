import ButsonTowers.ShortIntervalCliffordData
import Mathlib.LinearAlgebra.Matrix.Kronecker

namespace ButsonTowers.ShortIntervalClifford
open scoped Kronecker

/-- A symmetric sign matrix squaring to its order times the identity. -/
structure Flat (m : ℕ) where
  mat : Matrix (Fin m) (Fin m) ℚ
  sign : IsSignMatrix mat
  symm : mat.transpose=mat
  sq : mat*mat=(m:ℚ) • 1

private def joined {m n r : ℕ} (e : Fin r ≃ Fin m × Fin n)
    (A : Matrix (Fin m) (Fin m) ℚ) (B : Matrix (Fin n) (Fin n) ℚ) := (A ⊗ₖ B).submatrix e e

private theorem joined_mul {m n r : ℕ} (e : Fin r ≃ Fin m × Fin n)
    (A C : Matrix (Fin m) (Fin m) ℚ) (B D : Matrix (Fin n) (Fin n) ℚ) :
    joined e A B*joined e C D=joined e (A*C) (B*D) := by
  unfold joined
  rw [Matrix.submatrix_mul_equiv,←Matrix.mul_kronecker_mul]

private def flatProduct {m n r : ℕ} (e : Fin r ≃ Fin m × Fin n) (A : Flat m) (B : Flat n) :
    Flat r where
  mat := joined e A.mat B.mat
  sign := by
    intro i j
    rcases A.sign (e i).1 (e j).1 with h|h <;>
      rcases B.sign (e i).2 (e j).2 with l|l <;> simp [joined,h,l]
  symm := by
    change joined e A.mat.transpose B.mat.transpose=joined e A.mat B.mat
    rw [A.symm,B.symm]
  sq := by
    have card : r=m*n := by simpa using Fintype.card_congr e
    rw [joined_mul,A.sq,B.sq]
    simp only [joined,Matrix.smul_kronecker,Matrix.kronecker_smul,Matrix.one_kronecker_one,smul_smul]
    ext i j
    simp [Matrix.smul_apply,Matrix.one_apply,e.injective.eq_iff,mul_comm,show (r:ℚ)=m*n by exact_mod_cast card]

private theorem prod_comm {m n r : ℕ} (e : Fin r ≃ Fin m × Fin n) {A C : Flat m} {B D : Flat n}
    (ha : A.mat*C.mat=C.mat*A.mat) (hb : B.mat*D.mat=D.mat*B.mat) :
    (flatProduct e A B).mat*(flatProduct e C D).mat =
    (flatProduct e C D).mat*(flatProduct e A B).mat := by
  change joined e A.mat B.mat*joined e C.mat D.mat=joined e C.mat D.mat*joined e A.mat B.mat
  rw [joined_mul,joined_mul,ha,hb]

private theorem prod_anti_left {m n r : ℕ} (e : Fin r ≃ Fin m × Fin n) {A C : Flat m} {B D : Flat n}
    (ha : A.mat*C.mat= -(C.mat*A.mat)) (hb : B.mat*D.mat=D.mat*B.mat) :
    (flatProduct e A B).mat*(flatProduct e C D).mat =
    -((flatProduct e C D).mat*(flatProduct e A B).mat) := by
  change joined e A.mat B.mat*joined e C.mat D.mat= -(joined e C.mat D.mat*joined e A.mat B.mat)
  rw [joined_mul,joined_mul,ha,hb]
  ext i j
  simp [joined]

private theorem prod_anti_right {m n r : ℕ} (e : Fin r ≃ Fin m × Fin n) {A C : Flat m} {B D : Flat n}
    (ha : A.mat*C.mat=C.mat*A.mat) (hb : B.mat*D.mat= -(D.mat*B.mat)) :
    (flatProduct e A B).mat*(flatProduct e C D).mat =
    -((flatProduct e C D).mat*(flatProduct e A B).mat) := by
  change joined e A.mat B.mat*joined e C.mat D.mat= -(joined e C.mat D.mat*joined e A.mat B.mat)
  rw [joined_mul,joined_mul,ha,hb]
  ext i j
  simp [joined]

private structure Chain (k m : ℕ) where
  central : Flat m
  word : Fin k → Flat m
  comm : ∀ i, central.mat*(word i).mat=(word i).mat*central.mat
  anti : ∀ i j, i≠j → (word i).mat*(word j).mat= -((word j).mat*(word i).mat)

private def empty : Chain 0 1 where
  central := ⟨1,by intro i j; simp [Matrix.one_apply,Subsingleton.elim i j],by simp,by simp⟩
  word := Fin.elim0
  comm := by intro i; exact i.elim0
  anti := by intro i; exact i.elim0

/-- Prepend F to the central word, prepend G to each previous label, and
prepend E to the new central word. -/
private noncomputable def extend {k d : ℕ} (s : Chain k d) (E F G : Flat 16)
    (ef : E.mat*F.mat=F.mat*E.mat) (eg : E.mat*G.mat=G.mat*E.mat)
    (fg : F.mat*G.mat= -(G.mat*F.mat)) : Chain (k+1) (16*d) := by
  let e : Fin (16*d) ≃ Fin 16 × Fin d := Fintype.equivOfCardEq (by simp)
  refine ⟨flatProduct e E s.central, Fin.cases (flatProduct e F s.central)
    (fun i => flatProduct e G (s.word i)),?_,?_⟩
  · intro i
    cases i using Fin.cases with
    | zero => exact prod_comm e ef rfl
    | succ i => exact prod_comm e eg (s.comm i)
  · intro i j ne
    cases i using Fin.cases with
    | zero =>
      cases j using Fin.cases with
      | zero => exact False.elim (ne rfl)
      | succ j => exact prod_anti_left e fg (s.comm j)
    | succ i =>
      cases j using Fin.cases with
      | zero =>
        have gf : G.mat*F.mat= -(F.mat*G.mat) := by rw [fg,neg_neg]
        exact prod_anti_left e gf (s.comm i).symm
      | succ j => exact prod_anti_right e rfl (s.anti i j (fun h => ne (congrArg Fin.succ h)))

private noncomputable def chain (E F G : Flat 16) (ef : E.mat*F.mat=F.mat*E.mat)
    (eg : E.mat*G.mat=G.mat*E.mat) (fg : F.mat*G.mat= -(G.mat*F.mat)) :
    (k : ℕ) → Chain k (16^k)
  | 0 => empty
  | k+1 => by
    rw [pow_succ']
    exact extend (chain E F G ef eg fg k) E F G ef eg fg

/-- Separate the two families into disjoint tensor slots. A label acts by
the central word on every slot belonging to the other family. -/
noncomputable def familiesOfTriple (E F G : Flat 16) (ef : E.mat*F.mat=F.mat*E.mat)
    (eg : E.mat*G.mat=G.mat*E.mat) (fg : F.mat*G.mat= -(G.mat*F.mat)) (k : ℕ) :
    Families k (16^(2*k)) := by
  let s := chain E F G ef eg fg k
  let e : Fin (16^(2*k)) ≃ Fin (16^k) × Fin (16^k) :=
    Fintype.equivOfCardEq (by simp [two_mul,pow_add])
  let P (i : Fin k) := flatProduct e (s.word i) s.central
  let Q (i : Fin k) := flatProduct e s.central (s.word i)
  refine ⟨fun i => (P i).mat,fun i => (Q i).mat,
    fun i => (P i).sign,fun i => (Q i).sign,fun i => (P i).symm,fun i => (Q i).symm,
    fun i => (P i).sq,fun i => (Q i).sq,?_,?_,?_⟩
  · intro i j ne
    exact prod_anti_left e (s.anti i j ne) rfl
  · intro i j ne
    exact prod_anti_right e rfl (s.anti i j ne)
  · intro i j
    exact prod_comm e (s.comm i).symm (s.comm j)

end ButsonTowers.ShortIntervalClifford
