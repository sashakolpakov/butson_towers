import ButsonTowers.ScalarFrame
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The border and the two sectors in the skew-conference case of Kline's
paired transfer. The strand on row (s,h,c) records its conference half,
its order-two Hadamard index, and its copy. -/

namespace ButsonTowers.PairedBorder

open scoped BigOperators

abbrev Lane := (Fin 2 × Fin 2) × Fin 2

def laneId (l : Lane) : Nat := 4*l.1.1.val+2*l.1.2.val+l.2.val

private def atBit (a : Array Nat) (i j : Nat) : ℚ :=
  if a[i]!.testBit j then -1 else 1

def border (i j : Fin 8) : ℚ := atBit #[250,80,10,160,54,156,198,108] i j
def right (i : Fin 8) (j : Lane) : ℚ :=
  atBit #[5,10,80,160,201,198,156,108] i (laneId j)
def left (i : Lane) (j : Fin 8) : ℚ :=
  atBit #[15,165,195,105,0,170,204,102] (laneId i) j

def sigmaTwo : Matrix (Fin 2) (Fin 2) ℚ := !![0,1;-1,0]

def sigma : Matrix Lane Lane ℚ := fun i j =>
  if i.2=j.2 then sigmaTwo i.1.1 j.1.1 *
    (if i.1.2=1 ∧ j.1.2=1 then -1 else 1) else 0

private theorem border_sign : ∀ i j, border i j=1 ∨ border i j= -1 := by decide +kernel
private theorem right_sign : ∀ i j, right i j=1 ∨ right i j= -1 := by decide +kernel
private theorem left_sign : ∀ i j, left i j=1 ∨ left i j= -1 := by decide +kernel

set_option maxRecDepth 18000 in
theorem border_gram : ∀ i j, ∑ b, border i b*border j b = if i=j then 8 else 0 := by
  decide +kernel

set_option maxRecDepth 18000 in
theorem right_gram : ∀ i j, ∑ b, right i b*right j b = if i=j then 8 else 0 := by
  decide +kernel

set_option maxRecDepth 18000 in
theorem left_gram : ∀ i j, ∑ b, left i b*left j b = if i=j then 8 else 0 := by
  decide +kernel

set_option maxRecDepth 18000 in
theorem mixed_gram : ∀ i j,
    (∑ b, border i b * left j b) + 2 * (∑ b, right i b * sigma j b) = 0 := by
  decide +kernel

variable {T : Type*} [Fintype T] [DecidableEq T]
abbrev Core (T : Type*) := Lane × T
abbrev Index (T : Type*) := Fin 8 ⊕ (Core T × Fin 2)

def wave (a b : Fin 2) : ℚ := if a=b then 1 else -1

private theorem oneSector (a : Fin 2) (x u v : ℚ) :
    (∑ h, x*(u+wave a h*v))=2*(x*u) := by
  fin_cases a <;> simp [Fin.sum_univ_two,wave] <;> ring

private theorem twoSectors (a b : Fin 2) (u v x y : ℚ) :
    (∑ h, (u+wave a h*v)*(x+wave b h*y))=2*(u*x)+2*wave a b*(v*y) := by
  fin_cases a <;> fin_cases b <;> simp [Fin.sum_univ_two,wave] <;> ring

def joined (U V : Matrix (Core T) (Core T) ℚ) : Matrix (Index T) (Index T) ℚ
  | .inl i, .inl j => border i j
  | .inl i, .inr (j,_) => right i j.1
  | .inr (i,_), .inl j => left i.1 j
  | .inr (i,a), .inr (j,b) => U i j+wave a b*V i j

omit [DecidableEq T] in
private theorem repeated (f : Lane → ℚ) :
    (∑ j : Core T × Fin 2, f j.1.1) = (2*(Fintype.card T : ℚ))*(∑ l, f l) := by
  simp [Fintype.sum_prod_type, Fin.sum_univ_two, ← Finset.mul_sum, nsmul_eq_mul, mul_add]
  ring

omit [DecidableEq T] in
private theorem borderCore (U V : Matrix (Core T) (Core T) ℚ) (i : Fin 8)
    (j : Core T) (a : Fin 2)
    (hsum : ∀ j l, ∑ t : T, U j (l,t) = sigma j.1 l) :
    (∑ k : Index T, joined U V (.inl i) k * joined U V (.inr (j,a)) k)=0 := by
  rw [Fintype.sum_sum_type]
  change (∑ b, border i b*left j.1 b) +
    (∑ p : Core T × Fin 2, right i p.1.1*(U j p.1+wave a p.2*V j p.1))=0
  rw [Fintype.sum_prod_type]
  simp_rw [oneSector]
  rw [← Finset.mul_sum, Fintype.sum_prod_type]
  simp_rw [← Finset.mul_sum,hsum]
  exact mixed_gram i j.1

theorem joined_hadamard (U V : Matrix (Core T) (Core T) ℚ) (q : ℚ)
    (hq : q=2*(Fintype.card T : ℚ)+1)
    (hU : ∀ i j, (U*U.transpose) i j =
      (if i=j then 2*q else 0) - (if i.1=j.1 then 4 else 0))
    (hV : ∀ i j, (V*V.transpose) i j = if i=j then 2*q else 0)
    (hsum : ∀ j l, ∑ t : T, U j (l,t)=sigma j.1 l)
    (hflat : ∀ i j, (U i j=0 ∧ (V i j=1 ∨ V i j= -1)) ∨
        (V i j=0 ∧ (U i j=1 ∨ U i j= -1))) :
    IsHadamard (joined U V) := by
  have hcard : (Fintype.card (Index T) : ℚ) = 8*q := by
    simp [Index, Core, Lane, Fintype.card_sum, Fintype.card_prod, hq]
    ring
  refine ⟨Fintype.card_pos, ?_, ?_⟩
  · intro i j
    rcases i with i|⟨i,a⟩ <;> rcases j with j|⟨j,b⟩
    · exact border_sign i j
    · exact right_sign i j.1
    · exact left_sign i.1 j
    · rcases hflat i j with ⟨hu,hv|hv⟩|⟨hv,hu|hu⟩ <;>
        by_cases hab : a=b <;> norm_num [joined,hu,hv,wave,hab]
  · ext i j
    rw [Matrix.mul_apply, hcard]
    simp only [Matrix.transpose_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply]
    rcases i with i|⟨i,a⟩ <;> rcases j with j|⟨j,b⟩
    · rw [Fintype.sum_sum_type]
      change (∑ t, border i t*border j t)+(∑ p : Core T × Fin 2, right i p.1.1*right j p.1.1)=_
      rw [border_gram, repeated (fun l => right i l*right j l),right_gram]
      by_cases he : i=j
      · simp [he,hq]
        ring
      · simp [he]
    · rw [borderCore U V i j b hsum]
      simp
    · simp_rw [mul_comm (joined U V (.inr (i,a)) _) (joined U V (.inl j) _)]
      rw [borderCore U V j i a hsum]
      simp
    · rw [Fintype.sum_sum_type]
      change (∑ t, left i.1 t * left j.1 t) +
        (∑ p : Core T × Fin 2, (U i p.1+wave a p.2*V i p.1)*(U j p.1+wave b p.2*V j p.1))=_
      rw [left_gram, Fintype.sum_prod_type]
      simp_rw [twoSectors, Finset.sum_add_distrib, ← Finset.mul_sum]
      change _ + (2*(U*U.transpose) i j+(2*wave a b)*(V*V.transpose) i j)=_
      rw [hU,hV]
      by_cases hij : i=j
      · subst j
        by_cases hab : a=b <;> simp [hab,wave] <;> ring
      · by_cases he : i.1=j.1 <;> norm_num [hij,he]

end ButsonTowers.PairedBorder
