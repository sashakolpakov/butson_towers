import ButsonTowers.OrthogonalDesign
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Abel

/-! Generate the order-20 paired coefficient family from its five input
positions. The simultaneous translation by 3 changes reflection about
zero to the back diagonal on five points. -/

namespace ButsonTowers.PairedSource

open scoped BigOperators
open OrthogonalDesign GoethalsSeidel

abbrev PairIndex := Fin 10 × Fin 2
abbrev GroupIndex := Fin 4 × ZMod 5

def seed (k : Fin 4) (u : ZMod 5) : ℚ :=
  if k=0 ∧ u=0 then 1 else if k=1 ∧ (u=1 ∨ u=2) then 1
  else if k=2 ∧ u=3 then 1 else if k=2 ∧ u=4 then -1 else 0

def signedChannel : Matrix (Fin 4) (Fin 4) ℚ :=
  !![1,1,1,1; 1,-1,1,-1; 1,-1,-1,1; 1,1,-1,-1]

def word (i m : Fin 4) (u : ZMod 5) : ℚ :=
  signedChannel i m * seed (channel i m) u

private theorem self_corr : ∀ (i : Fin 4) (s : ZMod 5),
    (∑ k, ∑ u, word i k u * word i k (u+s)) = if s=0 then 5 else 0 := by
  decide +kernel

set_option maxRecDepth 20000 in
private theorem sum_corr : ∀ (i j : Fin 4), i ≠ j → ∀ s : ZMod 5,
    (∑ k, ∑ u, (word i k u+word j k u)*(word i k (u+s)+word j k (u+s))) =
      if s=0 then 10 else 0 := by decide +kernel

private theorem original_self (i : Fin 4) :
    gs (word i) * (gs (word i)).transpose = (5:ℚ) • 1 :=
  gs_gram _ _ (GroupAlgebra.sum_regular_gram _ _ (self_corr i))

private theorem original_cross (i j : Fin 4) (h : i≠j) :
    gs (word i)*(gs (word j)).transpose + gs (word j)*(gs (word i)).transpose = 0 := by
  have hh := gs_gram (word i+word j) 10
    (GroupAlgebra.sum_regular_gram (word i+word j) 10 (sum_corr i j h))
  rw [gs_add, Matrix.transpose_add, add_mul, mul_add, mul_add, original_self,
    original_self] at hh
  have double : (5:ℚ) • (1 : Matrix GroupIndex GroupIndex ℚ) + (5:ℚ) • 1 =
      (10:ℚ) • 1 := by rw [←add_smul];norm_num
  rw [←double] at hh
  let I5 : Matrix GroupIndex GroupIndex ℚ := (5:ℚ) • 1
  let X := gs (word i)*(gs (word j)).transpose
  let Y := gs (word j)*(gs (word i)).transpose
  have hs : (I5+I5)+(X+Y)=I5+I5 := by
    calc
      _ = (I5+X)+(Y+I5) := by abel
      _ = _ := hh
  exact add_left_cancel (hs.trans (add_zero _).symm)

private def decode (tab : Array Nat) (r : PairIndex) : GroupIndex :=
  let j := tab[2*r.1.val+r.2.val]!
  (⟨(j/5)%4, Nat.mod_lt _ (by decide)⟩,(j : ZMod 5)+3)

def rowMap := decode #[0,12,1,11,2,10,3,14,4,13,5,15,6,19,7,18,8,17,9,16]
def colMap := decode #[19,7,6,15,1,12,5,16,0,13,2,11,8,18,17,9,3,10,4,14]

private theorem row_inj : Function.Injective rowMap := by unfold Function.Injective; decide +kernel
private theorem col_bij : Function.Bijective colMap := by
  unfold Function.Bijective Function.Injective Function.Surjective
  decide +kernel

private noncomputable def colEquiv : PairIndex ≃ GroupIndex := Equiv.ofBijective colMap col_bij

def family (k : Fin 4) : Matrix PairIndex PairIndex ℚ :=
  (gs (word k)).submatrix rowMap colMap

private theorem pair_gram (i j : Fin 4) :
    family i * (family j).transpose =
    ((gs (word i))*(gs (word j)).transpose).submatrix rowMap rowMap := by
  change (gs (word i)).submatrix rowMap colEquiv *
    (gs (word j)).transpose.submatrix colEquiv rowMap = _
  rw [Matrix.submatrix_mul_equiv]

theorem self_gram (i : Fin 4) :
    family i * (family i).transpose = (5:ℚ) • 1 := by
  rw [pair_gram, original_self]
  ext a b
  by_cases h : a=b <;> simp [Matrix.smul_apply, Matrix.submatrix_apply, h, row_inj.eq_iff]

theorem cross_gram (i j : Fin 4) (h : i ≠ j) :
    family i * (family j).transpose + family j * (family i).transpose = 0 := by
  rw [pair_gram, pair_gram]
  change (((gs (word i))*(gs (word j)).transpose +
    (gs (word j))*(gs (word i)).transpose).submatrix rowMap rowMap) = _
  rw [original_cross i j h]
  rfl

def entry (k : Fin 4) (r c : PairIndex) : ℚ :=
  let a := rowMap r
  let b := colMap c
  entrySign a.1 b.1 * word k (channel a.1 b.1) (entryArgument a.1 b.1 a.2 b.2)

theorem family_apply (k : Fin 4) (r c : PairIndex) : family k r c = entry k r c :=
  gs_apply (word k) (rowMap r).1 (colMap c).1 (rowMap r).2 (colMap c).2

end ButsonTowers.PairedSource
