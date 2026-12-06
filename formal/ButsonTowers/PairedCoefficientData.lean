import ButsonTowers.ScalarFrame
import ButsonTowers.PairedCoefficientSource

/-! Literal signed coefficient data of the paired-design appendix. Both pair
permutations have already been applied. The table is compared against the
structural coefficient formula. Each tile is checked at all eight assignments
to the three remaining signs, after identifying the first two variables. -/

namespace ButsonTowers.PairedDesign

abbrev Outer := Fin 10 × Fin 2

private def labels : Array (Array Int) := #[
  #[-4, 1, 4, 2, 2, -4, -4, -2, 1, -4, 2, 1, 1, 3, 3, -2, 3, -1, -3, -3],
  #[-1, -4, 2, -4, 4, 1, -2, 4, 4, 2, 3, -3, 3, -1, 2, 3, 1, 3, -1, 2],
  #[2, 1, 1, -2, 1, -4, 4, 3, -3, -3, 2, -4, -2, -4, 3, -4, 2, 1, 3, -1],
  #[-1, 2, -2, -1, 4, 2, 3, -4, -1, 2, 4, 1, -4, 2, 4, 3, 3, -3, 1, 3],
  #[-2, -2, 1, 3, -3, -3, 1, 3, 3, -1, 1, -4, -4, 2, -4, 4, 2, -4, 2, 1],
  #[2, -2, 3, -1, -1, 2, 3, -1, 1, 3, 4, 2, 2, 4, -4, -4, 4, 1, 3, -3],
  #[3, -4, -2, 3, 3, -1, 1, -4, 2, 1, -3, -3, 4, -2, 2, 1, 1, -4, 2, -4],
  #[4, 3, 3, 2, 1, 3, -4, -1, 3, -3, -1, 2, -2, -4, -1, 2, 4, 2, 4, 1],
  #[3, 4, -4, -4, 2, 1, -2, 2, 2, -4, 3, -1, 1, 3, -2, 1, -3, -3, 1, -4],
  #[-4, 3, -4, 4, 3, -3, 2, 2, 4, 1, 1, 3, 3, -1, -1, -2, -1, 2, 4, 2],
  #[-3, 2, 2, -4, -4, 2, 1, -4, 4, -2, -1, -3, 3, -1, 1, -3, -1, -3, 2, 4],
  #[-3, -1, 4, 1, 2, 4, 4, 2, -2, -4, -3, 1, 1, 3, 2, 3, -3, 1, 4, -2],
  #[-4, 2, 1, -4, -1, -2, -3, 1, -4, 4, -1, 2, 2, -3, -1, 3, 2, -3, 4, -3],
  #[1, 4, 4, 2, -2, 1, 3, 2, 4, 4, 2, 1, -1, -3, 3, 1, -3, -2, -3, -4],
  #[-4, 1, -3, 1, -1, 4, 3, -1, -1, -3, 2, -2, 2, -4, -3, 2, 4, 2, -4, -3],
  #[2, 4, 3, 2, 4, 1, 1, 3, -3, 1, -2, -2, 4, 1, -3, -1, 2, -4, -3, 4],
  #[1, -3, 3, -1, 2, -3, 2, -3, -1, -3, 4, 4, 1, -4, -4, 2, -4, -2, -1, 2],
  #[2, 3, 1, 3, -3, -2, -1, -3, -3, 1, 4, -4, 4, 2, 1, 4, -2, 4, 2, 1],
  #[-1, 3, 2, -3, 4, -3, 2, -4, 2, 2, -4, -3, -3, 1, -4, 1, -1, 4, -1, -2],
  #[3, 1, -1, -3, -3, -4, 4, 1, 2, -2, -3, 4, 3, 2, 2, 4, 4, 1, -2, 1]]

private def position (x : Outer) : Nat := 2*x.1.val+x.2.val

private def rawCoeff (k r c : Nat) : Int :=
  let v := (labels[r]!)[c]!
  if v.natAbs = k+1 then (if v < 0 then -1 else 1) else 0

def coeffInt (k : Fin 4) (r c : Outer) : Int := rawCoeff k.val (position r) (position c)

/- The printed table agrees entry by entry with the coefficient matrices
generated from the five-entry T-sequences in the manuscript. -/
set_option maxRecDepth 120000 in
set_option maxHeartbeats 0 in
theorem checked_source : ∀ k r c, (coeffInt k r c : ℚ) = PairedSource.entry k r c := by
  decide +kernel

set_option maxRecDepth 120000 in
theorem checked_partition : ∀ r c : Outer, ∃ k,
    (coeffInt k r c=1 ∨ coeffInt k r c= -1) ∧ ∀ j, j≠k → coeffInt j r c=0 := by
  decide +kernel

def bitSign (b : Bool) : Int := if b then -1 else 1

def tileEntry (x y z : Bool) (r c : Outer) : Int :=
  ∑ k : Fin 4, coeffInt k r c * ![bitSign x, bitSign x, bitSign y, bitSign z] k

set_option maxRecDepth 120000 in
set_option maxHeartbeats 0 in
theorem checked_tiles : ∀ (r c : Fin 10) (x y z : Bool),
    tileEntry x y z (r,0) (c,0) * tileEntry x y z (r,0) (c,1) *
    tileEntry x y z (r,1) (c,0) * tileEntry x y z (r,1) (c,1) = -1 := by
  decide +kernel

end ButsonTowers.PairedDesign
