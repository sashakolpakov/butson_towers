import ButsonTowers.PaleyOrders

/-! The bordered skew conference matrix and its Paley Hadamard matrix over
every finite field of cardinality three modulo four. -/
namespace ButsonTowers.SkewPaleyField

variable (F : Type) [Field F] [Fintype F] [DecidableEq F]

/-- In projective coordinates the points are (1,0) and (x,1).
The entry is the quadratic character of the determinant of the two points. -/
noncomputable def conference : Matrix (Option F) (Option F) ℚ
  | none, none => 0
  | none, some _ => 1
  | some _, none => -1
  | some x, some y => (quadraticChar F (x-y) : ℚ)

private theorem reverse_character (hq : Fintype.card F % 4 = 3) (x y : F) :
    quadraticChar F (x-y) = -quadraticChar F (y-x) := by
  have minus : quadraticChar F (-1) = -1 :=
    quadraticChar_neg_one_iff_not_isSquare.mpr
      (by simpa [FiniteField.isSquare_neg_one_iff] using hq)
  rw [show x-y=(-1)*(y-x) by ring, map_mul, minus, neg_one_mul]

theorem zero_diagonal (i : Option F) : conference F i i = 0 := by
  cases i <;> simp [conference]

theorem off_diagonal (i j : Option F) (hne : i≠j) :
    conference F i j=1 ∨ conference F i j= -1 := by
  cases i with
  | none => cases j <;> simp_all [conference]
  | some x =>
    cases j with
    | none => simp [conference]
    | some y =>
      change ((quadraticChar F (x-y) : ℤ) : ℚ) = 1 ∨ ((quadraticChar F (x-y) : ℤ) : ℚ) = -1
      exact_mod_cast quadraticChar_dichotomy (sub_ne_zero.mpr
        (show x ≠ y from fun h => hne (congrArg some h)))

theorem skew (hq : Fintype.card F % 4=3) :
    (conference F).transpose = -conference F := by
  ext i j
  cases i with
  | none => cases j <;> simp [conference]
  | some x => cases j with
    | none => simp [conference]
    | some y => simp [conference,reverse_character F hq y x]

theorem gram (hq : Fintype.card F % 4=3) :
    conference F * (conference F).transpose = (Fintype.card F : ℚ) • 1 := by
  let sign : Option F → ℚ := fun i => i.elim 1 (fun _ => -1)
  let D := Matrix.diagonal sign
  let C : Matrix (Option F) (Option F) ℚ := PaleyOrders.conference
  have factor : conference F = D*C := by
    ext x y
    cases x with
    | none => cases y <;> simp [D,C,sign,Matrix.diagonal_mul,conference,PaleyOrders.conference]
    | some x => cases y with
      | none => simp [D,C,sign,Matrix.diagonal_mul,conference,PaleyOrders.conference]
      | some y => simp [D,C,sign,Matrix.diagonal_mul,conference,PaleyOrders.conference,
          reverse_character F hq x y]
  have invol : D*D=1 := by
    change Matrix.diagonal sign * Matrix.diagonal sign=1
    rw [Matrix.diagonal_mul_diagonal]
    have sq : (fun i => sign i * sign i) = fun _ => (1:ℚ) := by
      funext i; cases i <;> simp [sign]
    rw [sq,Matrix.diagonal_one]
  have hc : ringChar F ≠ 2 := fun h => by
    have := FiniteField.even_card_of_char_two h
    omega
  have cg : C*C.transpose = (Fintype.card F:ℚ) • 1 := PaleyOrders.conference_gram hc
  rw [factor,Matrix.transpose_mul,show D.transpose=D from Matrix.diagonal_transpose _,
    Matrix.mul_assoc,← Matrix.mul_assoc C,cg,Matrix.smul_mul,Matrix.one_mul,Matrix.mul_smul,invol]

theorem hadamard (hq : Fintype.card F % 4=3) : IsHadamard (1+conference F) := by
  refine ⟨Fintype.card_pos,?_,?_⟩
  · intro i j
    by_cases h : i=j
    · subst j; simp [Matrix.add_apply,zero_diagonal]
    · simpa [Matrix.add_apply,Matrix.one_apply,h] using off_diagonal F i j h
  · rw [Matrix.transpose_add,Matrix.transpose_one,add_mul,mul_add,Matrix.one_mul,
      Matrix.one_mul,mul_add,Matrix.mul_one,gram F hq,skew F hq]
    simp only [Fintype.card_option,Nat.cast_add,Nat.cast_one]
    module

end ButsonTowers.SkewPaleyField
