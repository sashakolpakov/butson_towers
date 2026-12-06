import ButsonTowers.FieldSpence
import ButsonTowers.Data.T631
import Mathlib.Tactic.NormNum.Prime

/-! The prime-power existence statement from the construction paper. The two
quadratic-character blocks give a repeated-member starter without finite
enumeration. This proves the orders independently of a chosen circulant basis. -/

namespace ButsonTowers

/-- A real Hadamard order for every prime power q ≡ 1 (mod 4) at every stage. -/
theorem uniform_spence {q : ℕ} (hq : IsPrimePow q) (hmod : q % 4 = 1) (r : ℕ) :
    HadamardExists (1262 * (q+1) * q^r) := by
  exact prime_power_spence_from_t Data.t631 Data.t631_corr Data.t631_onehot hq hmod r

/-- Eight additional named parameter choices in the main theorem. -/
theorem extended_spence_families {q : ℕ} (hq : q ∈ [25,73,157,181,193,233,10301,30757])
    (r : ℕ) : HadamardExists (1262 * (q+1) * q^r) := by
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · apply uniform_spence _ (by decide)
    exact (isPrimePow_nat_iff _).mpr ⟨5, 2, by decide, by decide, rfl⟩
  all_goals apply uniform_spence (Nat.Prime.isPrimePow (by norm_num)) (by decide)

/-- All six individually audited first expansions (three newly listed, three known). -/
theorem extended_spence_first_orders {n : ℕ}
    (hn : n ∈ [820300, 6817324, 31305172, 41572804, 47251804, 68806764]) :
    HadamardExists n := by
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hn
  rcases hn with rfl | rfl | rfl | rfl | rfl | rfl
  exacts [extended_spence_families (q:=25) (by decide) 1,
    extended_spence_families (q:=73) (by decide) 1,
    extended_spence_families (q:=157) (by decide) 1,
    extended_spence_families (q:=181) (by decide) 1,
    extended_spence_families (q:=193) (by decide) 1,
    extended_spence_families (q:=233) (by decide) 1]

end ButsonTowers
