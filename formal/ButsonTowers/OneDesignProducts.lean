import ButsonTowers.MultiplicativeTheorems

/-! Use the fixed design on one input width only. These statements concern
the resulting orders and make no assertion about preserving a quadruple. -/
namespace ButsonTowers.MultiplicativeOrders

private theorem extend_binary (xs : List ℕ) (hv : ValidInputs xs) {b : ℕ} (hb : 0<b)
    (start : HadamardExists (4*b)) : HadamardExists (4*(2^xs.length*b*xs.prod)) := by
  induction xs generalizing b with
  | nil => simpa using start
  | cons x xs ih =>
    have hx := hv x (by simp)
    have tail : ValidInputs xs := fun z hz => hv z (List.mem_cons_of_mem _ hz)
    have h := OrthogonalProducts.binary hb hx.1 start hx.2
    have h' : HadamardExists (4*(2*b*x)) := by convert h using 1; ring
    have complete := ih tail (b:=2*b*x) (Nat.mul_pos (Nat.mul_pos (by decide) hb) hx.1) h'
    convert complete using 1
    simp only [List.length_cons, pow_succ, List.prod_cons]
    ring

/-- The input order at the head already includes t; all other widths
use a bare witness. This gives the first product order in Theorem 1.1
by binary products alone. -/
theorem one_design_binary {t w : ℕ} (rest : List ℕ) (u : 0<t) (pw : 0<w)
    (head : HadamardExists (4*(t*w))) (hv : ValidInputs rest) :
    HadamardExists (2*t*((w::rest).map (fun n => 2*n)).prod) := by
  have prod_map (l : List ℕ) : (l.map (fun n => 2*n)).prod=2^l.length*l.prod := by
    induction l with
    | nil => simp
    | cons x xs ih => simp only [List.map_cons,List.prod_cons,List.length_cons,pow_succ,ih]; ring
  have h := extend_binary rest hv (b:=t*w) (by positivity) head
  rw [prod_map]
  convert h using 1
  simp only [List.length_cons,List.prod_cons,pow_succ]
  ring

/-- The optimized order uses normalized widths. This expression is integral
even when the power of two in the manuscript's unnormalized expression
has a negative exponent. -/
theorem one_design_optimal (twelve : MatrixProductRule 12 7) {t w : ℕ} (rest : List ℕ)
    (u : 0<t) (pw : 0<w) (head : HadamardExists (4*(t*w))) (hv : ValidInputs rest) :
    HadamardExists (4*2^((7*rest.length+10)/11)*t*(w::rest).prod) := by
  let xs := (t*w)::rest
  have valid : ValidInputs xs := by
    intro b h
    rcases List.mem_cons.mp h with rfl|ht
    · exact ⟨Nat.mul_pos u pw, head⟩
    · exact hv _ ht
  have h := optimal_product_from_twelve twelve xs (by simp [xs]) valid
  convert h using 1
  simp only [xs, List.length_cons, Nat.add_sub_cancel, List.prod_cons]
  ring

end ButsonTowers.MultiplicativeOrders
