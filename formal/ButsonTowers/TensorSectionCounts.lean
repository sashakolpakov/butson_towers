import ButsonTowers.TensorCharacterSections
import Mathlib.FieldTheory.Finite.GaloisField
import Mathlib.LinearAlgebra.Dual.Lemmas

namespace ButsonTowers.TensorCharacterSections

/-- The sign character of the additive group of two elements. -/
private def binaryCharacter : AddChar (ZMod 2) ℚ where
  toFun t := if t=0 then 1 else -1
  map_zero_eq_one' := by simp
  map_add_eq_mul' := by intro x y; fin_cases x <;> fin_cases y <;> decide +kernel

/-- Choosing a linear coordinate with value 1 at 1 supplies a nontrivial
rational sign character over every finite binary field. -/
theorem exists_binary_character (F : Type) [Field F] [Algebra (ZMod 2) F] :
    ∃ ψ : AddChar F ℚ, ψ ≠ 1 := by
  obtain ⟨l, hl⟩ := Module.Projective.exists_dual_eq_one (ZMod 2) (one_ne_zero' F)
  refine ⟨binaryCharacter.compAddMonoidHom l.toAddMonoidHom, AddChar.ne_one_iff.mpr ⟨1, ?_⟩⟩
  change (if l 1 = 0 then (1 : ℚ) else -1) ≠ 1
  norm_num [hl]

/-- The exact number of good control tuples, including the empty tuple. -/
theorem count_sections {F : Type} [Field F] [Fintype F] [DecidableEq F] [CharP F 2]
    {k : Type} [Fintype k] (ψ : AddChar F ℚ) (hψ : ψ ≠ 1) :
    Nat.card {z : k → F // IsHadamard (characterSection ψ (∏ j, z j))} =
      (Fintype.card F - 1) ^ Fintype.card k := by
  classical
  let e := Equiv.subtypeEquivRight (fun z : k → F => fixed_coordinates_iff ψ hψ z)
  rw [Nat.card_congr e, Nat.card_congr (Equiv.subtypePiEquivPi (p := fun (_ : k) (x : F) => x ≠ 0)),
    Nat.card_eq_fintype_card, Fintype.card_fun, Fintype.card_subtype_compl (fun x : F => x=0)]
  simp

noncomputable local instance (r : ℕ) : Fintype (GaloisField 2 r) := Fintype.ofFinite _
noncomputable local instance (r : ℕ) : DecidableEq (GaloisField 2 r) := Classical.decEq _

/-- At every positive binary degree, one explicit class of sign tensors attains
the advertised count for every number of remaining controls. -/
theorem binary_field_section_count {r : ℕ} (hr : 0 < r) (k : ℕ) :
    ∃ ψ : AddChar (GaloisField 2 r) ℚ, ψ ≠ 1 ∧
      Nat.card {z : Fin k → GaloisField 2 r //
        IsHadamard (characterSection ψ (∏ j, z j))} = (2^r-1)^k := by
  classical
  let F := GaloisField 2 r
  obtain ⟨ψ, hψ⟩ := exists_binary_character F
  refine ⟨ψ, hψ, ?_⟩
  have hc : Fintype.card F = 2^r := Nat.card_eq_fintype_card.symm.trans (GaloisField.card 2 r hr.ne')
  simpa only [hc, Fintype.card_fin] using count_sections (k:=Fin k) ψ hψ

end ButsonTowers.TensorCharacterSections
