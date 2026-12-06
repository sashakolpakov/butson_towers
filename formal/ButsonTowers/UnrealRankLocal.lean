import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring

/-! Three applications of the unreal tripling rule have four local coefficient
matrices of order 27. One change of row coordinates confines the two coefficients
of A₃ to seven rows and the other two to the same rows and ten more. -/

namespace ButsonTowers.UnrealRank
open scoped Kronecker

abbrev F := ZMod 3
abbrev Three := Fin 3
abbrev Axis := (Three × Three) × Three
abbrev Small := Matrix Three Three F
abbrev Local := Matrix Axis Axis F

def cyc : Small := !![0,1,-1; -1,0,1; 1,-1,0]
def ones : Small := fun _ _ => 1
def undo3 : Small := !![1,0,1; 0,2,1; 0,1,1]
def rI : Small := !![1,1,1; 0,1,2; 0,2,2]
def rC : Small := !![0,0,0; 1,1,1; 0,1,2]
def rJ : Small := !![0,0,0; 0,0,0; 1,1,1]

private theorem small_checks : undo3*rI=1 ∧ undo3*rC=cyc ∧ undo3*rJ=ones := by decide +kernel

def triple (A B C : Small) : Local := (A ⊗ₖ B) ⊗ₖ C
def undo : Local := triple undo3 undo3 undo3

/-- In order: coefficients of the original A,B in A₃, then of A,B in B₃. -/
def coeffs (I C J : Small) : Fin 4 → Local :=
  ![triple I C J, triple J I J+triple C C J,
    triple I J I+triple I C C, triple C J I+triple J I C+triple C C C]

def raw := coeffs 1 cyc ones
def reduced := coeffs rI rC rJ

theorem restore (k : Fin 4) : undo*reduced k=raw k := by
  have mul (A B C : Small) : undo*triple A B C=triple (undo3*A) (undo3*B) (undo3*C) := by
    rw [undo,triple,triple,triple,←Matrix.mul_kronecker_mul,←Matrix.mul_kronecker_mul]
  obtain ⟨hI,hC,hJ⟩ := small_checks
  fin_cases k <;> simp [reduced,raw,coeffs,Matrix.mul_add,mul,hI,hC,hJ]

def primary (p : Axis) : Bool :=
  decide (p.2=2 ∧ (1≤p.1.2 ∨ p.1.1=2))

def secondary (p : Axis) : Bool :=
  !primary p && decide (p.1.2=2 ∨ (1≤p.2 ∧ (1≤p.1.2 ∨ p.1.1=2)))

abbrev Primary := {p : Axis // primary p=true}
abbrev Secondary := {p : Axis // secondary p=true}

theorem axis_counts : Fintype.card Primary=7 ∧ Fintype.card Secondary=10 := by decide +kernel

set_option maxRecDepth 100000 in
theorem primary_support : ∀ i j : Axis, primary i=false →
    reduced 0 i j=0 ∧ reduced 1 i j=0 := by decide +kernel

set_option maxRecDepth 100000 in
theorem total_support : ∀ i j : Axis, primary i=false → secondary i=false →
    reduced 2 i j=0 ∧ reduced 3 i j=0 := by decide +kernel

def step (a b : F) (i j : Three) : F×F :=
  (b*ones i j, a*(1:Small) i j+b*cyc i j)

/-- The three physical indices are in chronological tripling order. -/
def threeSteps (a b : F) (i j : Axis) : F×F :=
  let s := step a b i.1.1 j.1.1
  let t := step s.1 s.2 i.1.2 j.1.2
  step t.1 t.2 i.2 j.2

theorem threeSteps_eq (a b : F) (i j : Axis) :
    threeSteps a b i j =
      (a*raw 0 i j+b*raw 1 i j, a*raw 2 i j+b*raw 3 i j) := by
  apply Prod.ext <;> simp [threeSteps,step,raw,coeffs,triple] <;> ring

end ButsonTowers.UnrealRank
