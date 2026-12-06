import ButsonTowers.ScalarFrame
import Mathlib.Tactic.Ring
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic

/-! Every coordinate section of the product over pairs has the donor's Gram
matrix up to switching row signs. This applies to arbitrary square sign donors. -/

namespace ButsonTowers.TensorSignSections
open scoped BigOperators

abbrev Edge (d : ℕ) := {p : Fin d × Fin d // p.1 < p.2}

def pairProduct {α : Type*} {d : ℕ} (H : Matrix α α ℚ) (z : Fin d → α) : ℚ :=
  ∏ p : Edge d, H (z p.val.1) (z p.val.2)

def fill {α : Type*} {d : ℕ} (z : Fin d → α) (i j : Fin d) (x y : α) (t : Fin d) : α :=
  if t=i then x else if t=j then y else z t

private theorem sign_prod {ι : Type*} (s : Finset ι) (f : ι → ℚ)
    (h : ∀ i ∈ s, f i = 1 ∨ f i = -1) : (∏ i ∈ s, f i) = 1 ∨ (∏ i ∈ s, f i) = -1 := by
  apply sq_eq_one_iff.mp
  rw [← Finset.prod_pow]
  apply Finset.prod_eq_one
  intro i hi
  rcases h i hi with h' | h' <;> simp [h']

/-- Fix any two free axes in their natural order. Every remaining factor is
either a row sign or a column sign. -/
theorem section_switching {α : Type*} {d : ℕ} (H : Matrix α α ℚ) (hH : IsSignMatrix H)
    (z : Fin d → α) (i j : Fin d) (hij : i < j) :
    ∃ l r : α → ℚ, (∀ x, l x = 1 ∨ l x = -1) ∧ (∀ y, r y = 1 ∨ r y = -1) ∧
      ∀ x y, pairProduct H (fill z i j x y) = l x * H x y * r y := by
  let e : Edge d := ⟨(i,j), hij⟩
  let rest := Finset.univ.erase e
  let value (p : Edge d) (x y : α) := H (fill z i j x y p.val.1) (fill z i j x y p.val.2)
  let touches (p : Edge d) := p.val.1=i ∨ p.val.2=i
  let L (p : Edge d) (x : α) := if touches p then value p x (z j) else 1
  let R (p : Edge d) (y : α) := if touches p then 1 else value p (z i) y
  refine ⟨fun x => ∏ p ∈ rest, L p x, fun y => ∏ p ∈ rest, R p y, ?_, ?_, ?_⟩
  · intro x; apply sign_prod; intro p _
    dsimp only [L]; split <;> first | exact hH _ _ | exact Or.inl rfl
  · intro y; apply sign_prod; intro p _
    dsimp only [R]; split <;> first | exact hH _ _ | exact Or.inl rfl
  · intro x y
    change (∏ p : Edge d, value p x y) = _
    rw [← Finset.mul_prod_erase Finset.univ (fun p => value p x y) (Finset.mem_univ e)]
    have he : value e x y = H x y := by simp [value, e, fill, hij.ne']
    have hrest : ∀ p ∈ rest, value p x y = L p x * R p y := by
      intro p hp
      have hne : p ≠ e := (Finset.mem_erase.mp hp).1
      by_cases ht : touches p
      · have h₁ : p.val.1 ≠ j := by
          rcases ht with ht | ht
          · exact ht ▸ hij.ne
          · have := p.property; omega
        have h₂ : p.val.2 ≠ j := by
          intro h
          rcases ht with ht | ht
          · exact hne (Subtype.ext (Prod.ext ht h))
          · exact hij.ne (ht.symm.trans h)
        simp [L, R, ht, value, fill, h₁, h₂]
      · have h₁ : p.val.1 ≠ i := fun h => ht (Or.inl h)
        have h₂ : p.val.2 ≠ i := fun h => ht (Or.inr h)
        simp [L, R, ht, value, fill, h₁, h₂]
    rw [he]
    change H x y * (∏ p ∈ rest, value p x y) = _
    rw [Finset.prod_congr rfl hrest, Finset.prod_mul_distrib]
    ring

/-- Inner products of switched rows acquire just the two row signs. -/
theorem switching_gram {α : Type*} [Fintype α] (H S : Matrix α α ℚ) (l r : α → ℚ)
    (hr : ∀ y, r y = 1 ∨ r y = -1) (hs : ∀ x y, S x y = l x * H x y * r y)
    (x y : α) : (S * S.transpose) x y = l x * l y * (H * H.transpose) x y := by
  simp only [Matrix.mul_apply, Matrix.transpose_apply, hs, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro t _
  rcases hr t with h | h <;> rw [h] <;> ring

/-- The squared singular values, including multiplicities and zeros, agree
for every coordinate section. We express this over the rationals by the
characteristic polynomial of its row Gram. -/
theorem section_gram_charpoly {α : Type*} [Fintype α] [DecidableEq α] {d : ℕ}
    (H : Matrix α α ℚ) (hH : IsSignMatrix H) (z : Fin d → α)
    (i j : Fin d) (hij : i < j) :
    let S : Matrix α α ℚ := fun x y => pairProduct H (fill z i j x y)
    (S * S.transpose).charpoly = (H * H.transpose).charpoly := by
  let S : Matrix α α ℚ := fun x y => pairProduct H (fill z i j x y)
  obtain ⟨l, r, hl, hr, hs⟩ := section_switching H hH z i j hij
  let D := Matrix.diagonal l
  have hD : D * D = 1 := by
    rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1
    funext x
    rcases hl x with e | e <;> simp [e]
  have heq : S * S.transpose = D * (H * H.transpose * D) := by
    ext x y
    rw [switching_gram H S l r hr hs]
    simp only [D, Matrix.diagonal_mul, Matrix.mul_diagonal]
    ring
  change (S * S.transpose).charpoly = _
  rw [heq, Matrix.charpoly_mul_comm D, Matrix.mul_assoc, hD, Matrix.mul_one]

end ButsonTowers.TensorSignSections
