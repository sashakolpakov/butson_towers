import ButsonTowers.PrimeOutputSieve

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

private inductive Kind | first | second deriving DecidableEq
private def family : Kind → ℕ → Set ℕ | .first => firstFamily | .second => secondFamily
private def coefficient : Kind → ℕ → ℕ | .first,t => 2*t | .second,t => t
private def residue : Kind → ℕ | .first => 1 | .second => 3
private def core (k : Kind) (t : ℕ) := primeOutput (coefficient k t) (residue k)

private theorem coefficient_pos (k : Kind) {t : ℕ} (ht : 0<t) : 0<coefficient k t := by
  cases k <;> simp [coefficient,ht]

private theorem family_limit (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (k : Kind) {t : ℕ} (ht : 0<t) {c : ℝ} (hc : 1<c) :
    BinDensity (family k t) c ((c-1)/(2*(coefficient k t:ℝ))) := by
  cases k with
  | first =>
    have h := firstFamily_asymptotic (show PrimeNumberTheoremOneFour from one) ht hc
    change BinDensity (firstFamily t) c ((c-1)/(4*t)) at h
    change BinDensity (firstFamily t) c ((c-1)/(2*((2*t:ℕ):ℝ)))
    convert h using 1
    push_cast; ring
  | second => exact secondFamily_asymptotic three ht hc

private theorem core_remainder (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (k : Kind) {t : ℕ} (ht : 0<t) {c : ℝ} (hc : 1<c) :
    BinDensity (family k t \ core k t) c 0 := by
  have h : ProgressionPNT (residue k) := by cases k <;> first | exact one | exact three
  apply (family_limit one three k ht hc).remainder
    (primeOutput_closed_asymptotic (coefficient_pos k ht) h hc)
  cases k <;> first | exact firstPrimeCore_subset t | exact primeOutput_subset_second t

private theorem family_overlap (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (sieve : LinearPairUpperSieve) (i j : Kind) {t u : ℕ} (ht : 0<t) (hu : 0<u)
    (different : coefficient i t≠coefficient j u ∨ residue i≠residue j) {c : ℝ} (hc : 1<c) :
    BinDensity (family i t∩family j u) c 0 := by
  have hcore : BinDensity (core i t∩core j u) c 0 :=
    primeOutput_overlap sieve (coefficient_pos i ht) (coefficient_pos j hu) different hc
  have h := (hcore.zero_union (core_remainder one three i ht hc)).zero_union (core_remainder one three j hu hc)
  apply h.zero_subset
  intro n hn
  by_cases hi : n∈core i t <;> by_cases hj : n∈core j u
  · exact Or.inl (Or.inl ⟨hi,hj⟩)
  · exact Or.inr ⟨hn.2,hj⟩
  · exact Or.inl (Or.inr ⟨hn.1,hi⟩)
  · exact Or.inr ⟨hn.2,hj⟩

def combinedFamily (t : ℕ) := firstFamily t∪secondFamily t

/-- The two-family closed-interval count, including exceptional prime
powers and all recurrence stages of the first family. -/
theorem combinedFamily_asymptotic (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (sieve : LinearPairUpperSieve) {t : ℕ} (ht : 0<t) {c : ℝ} (hc : 1<c) :
    BinDensity (combinedFamily t) c (3*(c-1)/(4*t)) := by
  have hi := family_overlap one three sieve .first .second ht ht (Or.inr (by decide)) hc
  have h := (family_limit one three .first ht hc).union (family_limit one three .second ht hc) hi
  change BinDensity (combinedFamily t) c _ at h
  convert h using 1
  simp [coefficient]
  ring

theorem combinedFamily_overlap (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (sieve : LinearPairUpperSieve) {t u : ℕ} (ht : 0<t) (hu : 0<u) (ne : t≠u) {c : ℝ} (hc : 1<c) :
    BinDensity (combinedFamily t∩combinedFamily u) c 0 := by
  have ff := family_overlap one three sieve .first .first ht hu (Or.inl (by
    change 2*t≠2*u; omega)) hc
  have fg := family_overlap one three sieve .first .second ht hu (Or.inr (by decide)) hc
  have gf := family_overlap one three sieve .second .first ht hu (Or.inr (by decide)) hc
  have gg := family_overlap one three sieve .second .second ht hu (Or.inl ne) hc
  apply (((ff.zero_union fg).zero_union gf).zero_union gg).zero_subset
  rintro n ⟨(h|h),(k|k)⟩
  · exact Or.inl (Or.inl (Or.inl ⟨h,k⟩))
  · exact Or.inl (Or.inl (Or.inr ⟨h,k⟩))
  · exact Or.inl (Or.inr ⟨h,k⟩)
  · exact Or.inr ⟨h,k⟩

end ButsonTowers.MultiplicativeOrders
