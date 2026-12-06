import ButsonTowers.MultiplicativeOrders
import Mathlib.Tactic

namespace ButsonTowers.MultiplicativeOrders

/-- Replacing an input leaf by an arbitrary previously assembled tree adds
its cost and replaces that one input by all its leaves. This permits merging
subproducts in any order when applying the lower bound. -/
theorem graft_cost {k c m d : ℕ} (h : ProductCost k c) (h' : ProductCost m d) :
    ProductCost (k+m-1) (c+d) := by
  have pos {l e : ℕ} (t : ProductCost l e) : 0<l := by induction t <;> omega
  induction h' with
  | leaf => simpa using h
  | binary h' ih => convert ProductCost.binary ih using 1 <;> have := pos h' <;> omega
  | four h' ih => convert ProductCost.four ih using 1 <;> have := pos h' <;> omega
  | twelve h' ih => convert ProductCost.twelve ih using 1 <;> have := pos h' <;> omega
  | kronecker h' ih => convert ProductCost.kronecker ih using 1 <;> have := pos h' <;> omega
  | double h' ih => convert ProductCost.double ih using 1 <;> omega

/-- A literal list of input orders, divided by four. -/
def ValidInputs (a : List ℕ) : Prop :=
  ∀ n ∈ a, 0 < n ∧ HadamardExists (4*n)

/-- Arity and power-of-two cost of one of the published product theorems.
No restriction is placed on repetitions in the list. -/
def MatrixProductRule (s c : ℕ) : Prop :=
  ∀ a : List ℕ, a.length = s → ValidInputs a → HadamardExists (4*2^c*a.prod)

private theorem scaled_merge
    {k e s c : ℕ} (hs : 0 < s)
    (base : ∀ a : List ℕ, a.length=k → ValidInputs a → HadamardExists (4*2^e*a.prod))
    (merge : MatrixProductRule s c) (a : List ℕ) (ha : a.length=k+(s-1))
    (hk : 0 < k) (hA : ValidInputs a) :
    HadamardExists (4*2^(e+c)*a.prod) := by
  have hs' : s ≤ a.length := by omega
  let first := a.take s
  let rest := a.drop s
  have hl : first.length=s := by simp [first, Nat.min_eq_left hs']
  have hv : ValidInputs first := fun n hn => hA n (List.mem_of_mem_take hn)
  have hprod : 0 < first.prod :=
    List.prod_pos (fun n hn => (hv n hn).1)
  have hmerge := merge first hl hv
  let b := (2^c*first.prod)::rest
  have hbl : b.length=k := by simp [b, rest]; omega
  have hb : ValidInputs b := by
    intro n hn
    rcases List.mem_cons.mp hn with rfl | h
    · exact ⟨by positivity, by simpa [mul_assoc] using hmerge⟩
    · exact hA n (List.mem_of_mem_drop h)
  have hresult := base b hbl hb
  have hal : a.prod = first.prod * rest.prod := by
    rw [← List.prod_append, List.take_append_drop]
  convert hresult using 1
  simp only [b, List.prod_cons, pow_add, hal]
  ring

/-- Attainability for the actual Hadamard-existence predicate, with the
three classical results stated separately. The minimum itself is proved
in 'least_product_cost', independently of these mathematical inputs. -/
theorem optimal_hadamard_product (binary : MatrixProductRule 2 1)
    (four : MatrixProductRule 4 2) (twelve : MatrixProductRule 12 7)
    (a : List ℕ) (ha : 0 < a.length) (hv : ValidInputs a) :
    HadamardExists (4*2^((7*(a.length-1)+10)/11)*a.prod) := by
  suffices assembly : ∀ b f t : ℕ, ∀ z : List ℕ, z.length=1+b+3*f+11*t →
      ValidInputs z → HadamardExists (4*2^(b+2*f+7*t)*z.prod) by
    let r := (a.length-1)%11
    have hr : r<11 := Nat.mod_lt _ (by decide)
    have hc : r%3+2*(r/3)=(7*r+10)/11 := by interval_cases r <;> decide
    have he : a.length-1=r+11*((a.length-1)/11) := (Nat.mod_add_div _ _).symm
    have hexp : (7*(a.length-1)+10)/11 = r%3+2*(r/3)+7*((a.length-1)/11) := by omega
    rw [hexp]
    exact assembly (r%3) (r/3) ((a.length-1)/11) a (by omega) hv
  intro b f t
  induction t with
  | succ t ih =>
    intro z hz hvz
    have h := scaled_merge (by decide : 0 < 12) ih twelve z (by omega) (by omega) hvz
    rwa [show b+2*f+7*t+7=b+2*f+7*(t+1) by omega] at h
  | zero =>
    simp only [Nat.mul_zero, Nat.add_zero]
    induction f with
    | succ f ih =>
      intro z hz hvz
      have h := scaled_merge (by decide : 0 < 4) ih four z (by omega) (by omega) hvz
      rwa [show b+2*f+2=b+2*(f+1) by omega] at h
    | zero =>
      simp only [Nat.mul_zero, Nat.add_zero]
      induction b with
      | succ b ih =>
        intro z hz hvz
        have h := scaled_merge (by decide : 0 < 2) ih binary z (by omega) (by omega) hvz
        exact h
      | zero =>
        rintro (_ | ⟨x, xs⟩) hz hvz
        · simp at hz
        · cases xs with
          | nil => simpa using (hvz x (by simp)).2
          | cons y ys => simp at hz

end ButsonTowers.MultiplicativeOrders
