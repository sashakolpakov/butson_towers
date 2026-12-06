import ButsonTowers.BlockBootstrap
import ButsonTowers.BlockBootstrapClasses
import ButsonTowers.UnrealRankPaley

namespace ButsonTowers.BlockBootstrap
open Matrix

def RankWitness (n r : ℕ) : Prop := ∃ A : Matrix (Fin n) (Fin n) ℤ,
  IsHadamard (A.map (Int.cast : ℤ → ℚ)) ∧ (A.map (Int.cast : ℤ → ModThree)).rank=r

private theorem map_pair {ι R : Type*} [Ring R] (f : ℤ →+* R)
    (A B : Matrix ι ι ℤ) : (pair A B).map f = pair (A.map f) (B.map f) := by
  ext i j
  cases i <;> cases j <;> simp [pair]

private theorem double_witness {n a b : ℕ} (ha : RankWitness n a) (hb : RankWitness n b) :
    RankWitness (n+n) (a+b) := by
  obtain ⟨A,hA,rA⟩ := ha
  obtain ⟨B,hB,rB⟩ := hb
  let e : (Fin n⊕Fin n) ≃ Fin (n+n) := finSumFinEquiv
  refine ⟨(pair A B).reindex e e,?_,?_⟩
  · change IsHadamard (((pair A B).map (Int.castRingHom ℚ)).submatrix e.symm e.symm)
    apply hadamard_reindex _ e.symm
    rw [map_pair]; exact pair_hadamard _ _ hA hB
  · change (((pair A B).map (Int.castRingHom ModThree)).reindex e e).rank=a+b
    rw [Matrix.rank_reindex, map_pair, pair_rank]; exact congrArg₂ (·+·) rA rB

/-- Use k copies of the second matrix among the 2^ℓ independently chosen
blocks. The displayed rank counts every k exactly once when a<b. -/
theorem block_ranks {n a b : ℕ} (hab : a≤b) (ha : RankWitness n a) (hb : RankWitness n b)
    (ℓ k : ℕ) (hk : k≤2^ℓ) : RankWitness (2^ℓ*n) (2^ℓ*a+k*(b-a)) := by
  induction ℓ generalizing k with
  | zero =>
    simp only [pow_zero, one_mul] at *
    interval_cases k
    · simpa using ha
    · simpa [Nat.add_sub_of_le hab] using hb
  | succ ℓ ih =>
    let m := 2^ℓ
    let l := min k m
    have hl : l≤m := min_le_right ..
    have hr : k-l≤m := by
      have h : k≤m*2 := by simpa [m,pow_succ] using hk
      dsimp only [l]; omega
    have lk : l≤k := min_le_left ..
    have hh := double_witness (ih l hl) (ih (k-l) hr)
    have ord : m*n+m*n=2^(ℓ+1)*n := by dsimp [m]; rw [pow_succ]; ring
    have ranks : (m*a+l*(b-a))+(m*a+(k-l)*(b-a))=2^(ℓ+1)*a+k*(b-a) := by
      rw [pow_succ]; change _=m*2*a+_
      calc
        _ = m*2*a+(l+(k-l))*(b-a) := by ring
        _ = _ := by rw [Nat.add_sub_of_le lk]
    exact ord ▸ ranks ▸ hh

/-- The density paper's matrix bootstrap, counting signed-permutation and
transpose equivalence classes of genuine real Hadamard matrices. -/
theorem inequivalent_doublings (ℓ : ℕ) :
    2^ℓ+1 ≤ ShortIntervalMultiplicity.matrixClassCount (2^ℓ*885924) := by
  have lo : RankWitness 885924 246090 :=
    ⟨UnrealRank.savedSeed,UnrealRank.savedSeed_hadamard,UnrealRank.savedSeed_rank⟩
  have hi : RankWitness 885924 442962 :=
    ⟨UnrealRank.paleySeed,UnrealRank.paleySeed_hadamard,UnrealRank.paleySeed_rank⟩
  have h (i : Fin (2^ℓ+1)) := block_ranks (by decide : 246090≤442962) lo hi ℓ i.val
    (Nat.le_of_lt_succ i.isLt)
  choose M had rank using h
  apply ShortIntervalMultiplicity.rank_family_le_class_count M had
  intro i j he
  apply Fin.ext
  change ((M i).map _).rank = ((M j).map _).rank at he
  rw [rank i, rank j] at he
  omega

end ButsonTowers.BlockBootstrap
