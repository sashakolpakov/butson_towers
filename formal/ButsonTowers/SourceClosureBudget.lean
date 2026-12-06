import Mathlib.Data.Nat.Factorization.Basic
import ButsonTowers.MultiplicativeOrders

namespace ButsonTowers.MultiplicativeOrders

/-- Number of inputs and dyadic cost of an operation on orders divided by four. -/
inductive ClosureStep : ℕ → ℕ → Prop where
  | double : ClosureStep 1 1
  | binary : ClosureStep 2 1
  | four : ClosureStep 4 2
  | twelve : ClosureStep 12 7
  | kronecker : ClosureStep 2 2

private theorem ClosureStep.budget {s e : ℕ} (h : ClosureStep s e) : 7*s≤11*e+7 := by
  cases h <;> decide

/-- Each input of a product node may itself be an arbitrary prior expression. -/
inductive SourceIndex (A : Set ℕ) : ℕ → Prop where
  | source {a} : a ∈ A → SourceIndex A a
  | rule (l : List ℕ) (e : ℕ) : ClosureStep l.length e →
      (∀ a ∈ l, SourceIndex A a) → SourceIndex A (2^e*l.prod)

def sourceClosure (A : Set ℕ) : Set ℕ :=
  (fun a : ℕ => 4*a) '' {a | SourceIndex A a}

private def Budgeted (A : Set ℕ) (a : ℕ) : Prop :=
  ∃ (l : List ℕ) (b : ℕ), (∀ u ∈ l, u∈A) ∧ a=2^b*l.prod ∧ 7*l.length≤11*b+7

private theorem concatenate_budgets {A : Set ℕ} (q : List ℕ) (h : ∀ a ∈ q, Budgeted A a) :
    ∃ (l : List ℕ) (b : ℕ), (∀ u ∈ l, u∈A) ∧ q.prod=2^b*l.prod ∧
      7*l.length≤11*b+7*q.length := by
  induction q with
  | nil => exact ⟨[],0,by simp,by simp,by simp⟩
  | cons a q ih =>
    obtain ⟨l,b,hl,ha,hb⟩ := h a (by simp)
    obtain ⟨r,d,hr,hq,hd⟩ := ih (fun z hz => h z (by simp [hz]))
    refine ⟨l++r,b+d,?_,?_,?_⟩
    · intro z hz
      exact (List.mem_append.mp hz).elim (hl z) (hr z)
    · rw [List.prod_cons,ha,hq,List.prod_append,pow_add]
      ring
    · simp only [List.length_append,List.length_cons]
      omega

theorem sourceClosure_budget {A : Set ℕ} {n : ℕ} (h : n∈sourceClosure A) :
    ∃ (l : List ℕ) (b : ℕ), (∀ a ∈ l, a∈A) ∧ n=4*2^b*l.prod ∧ 7*l.length≤11*b+7 := by
  obtain ⟨a,ha,rfl⟩ := h
  have hb : Budgeted A a := by
    change SourceIndex A a at ha
    induction ha with
    | source ha => exact ⟨[_],0,by simpa,by simp,by simp⟩
    | rule q e step _ ih =>
      obtain ⟨l,b,hl,hq,hb⟩ := concatenate_budgets q ih
      have hs : 7*q.length≤11*e+7 := step.budget
      refine ⟨l,e+b,hl,?_,by omega⟩
      rw [hq,pow_add,mul_assoc]
  obtain ⟨l,b,hl,ha,hb⟩ := hb
  exact ⟨l,b,hl,by rw [ha,mul_assoc],hb⟩

/-- The output's dyadic valuation also bounds its number of source leaves. -/
theorem sourceClosure_valuation_budget {A : Set ℕ} {n : ℕ} (nonzero : n≠0) (h : n∈sourceClosure A) :
    ∃ (l : List ℕ) (b : ℕ), (∀ a∈l, a∈A) ∧ n=4*2^b*l.prod ∧
      b+2≤n.factorization 2 ∧ l.length≤1+11*(n.factorization 2-2)/7 := by
  obtain ⟨l,b,hl,hn,budget⟩ := sourceClosure_budget h
  have divisor : 2^(b+2)∣n := ⟨l.prod,by rw [hn,pow_add]; ring⟩
  have bound := (Nat.prime_two.pow_dvd_iff_le_factorization nonzero).mp divisor
  exact ⟨l,b,hl,hn,bound,by omega⟩

end ButsonTowers.MultiplicativeOrders
