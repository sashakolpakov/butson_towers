import ButsonTowers.ShortIntervalDesign

namespace ButsonTowers.ShortIntervalMultiplicity
noncomputable section
variable {n : ℕ}
abbrev IsSign (x : ℚ) := x=1 ∨ x= -1

def Signed (A B : Square n) : Prop :=
  ∃ (p q : Equiv.Perm (Fin n)) (a b : Fin n → ℚ), (∀i, IsSign (a i)) ∧
    (∀j, IsSign (b j)) ∧ ∀ i j, B i j = a i*b j*A (p i) (q j)

def MatrixEquivalent (A B : Square n) : Prop := Signed A B ∨ Signed A.transpose B

/-- Design isomorphism keeps the positive borders, permutes the points,
and independently permutes the blocks. -/
def Relabel (z : Fin n) (A B : Square n) : Prop :=
  ∃ p q : Equiv.Perm (Fin n), p z=z ∧ q z=z ∧ ∀i j, B i j=A (p i) (q j)

private theorem sign_times {x y : ℚ} (a : IsSign x) (b : IsSign y) : IsSign (x*y) := by
  rcases a with h|h <;> rcases b with k|k <;> simp [IsSign,h,k]
private theorem square_sign {x : ℚ} (h : IsSign x) : x*x=1 := by
  rcases h with h|h <;> simp [h]

theorem Signed.refl (A : Square n) : Signed A A :=
  ⟨.refl _,.refl _,1,1,fun _ => Or.inl rfl,fun _ => Or.inl rfl,by simp⟩

theorem Signed.symm {A B : Square n} (h : Signed A B) : Signed B A := by
  obtain ⟨p,q,a,b,sa,sb,h⟩ := h
  refine ⟨p.symm,q.symm,a ∘ p.symm,b ∘ q.symm,fun i => sa _,fun j => sb _,?_⟩
  intro i j
  rw [h]
  simp only [Function.comp_apply,Equiv.apply_symm_apply]
  have x := square_sign (sa (p.symm i))
  have y := square_sign (sb (q.symm j))
  calc
    A i j = (a (p.symm i)*a (p.symm i))*(b (q.symm j)*b (q.symm j))*A i j := by rw [x,y]; ring
    _ = _ := by ring

theorem Signed.trans {A B C : Square n} (h : Signed A B) (g : Signed B C) : Signed A C := by
  obtain ⟨p,q,a,b,sa,sb,h⟩ := h
  obtain ⟨p',q',a',b',sa',sb',g⟩ := g
  refine ⟨p'.trans p,q'.trans q,fun i=>a' i*a (p' i),fun j=>b' j*b (q' j),
    fun i=>sign_times (sa' i) (sa _),fun j=>sign_times (sb' j) (sb _),?_⟩
  intro i j
  rw [g,h]
  simp only [Equiv.trans_apply]
  ring

theorem Signed.transpose {A B : Square n} (h : Signed A B) : Signed A.transpose B.transpose := by
  obtain ⟨p,q,a,b,sa,sb,h⟩ := h
  refine ⟨q,p,b,a,sb,sa,fun i j => ?_⟩
  simpa [Matrix.transpose_apply,mul_comm (a j) (b i)] using h j i

theorem matrix_equivalence : Equivalence (@MatrixEquivalent n) := by
  constructor
  · exact fun A => Or.inl (Signed.refl A)
  · rintro A B (h|h)
    · exact Or.inl h.symm
    · exact Or.inr (by simpa using h.symm.transpose)
  · rintro A B C (h|h) (g|g)
    · exact Or.inl (h.trans g)
    · exact Or.inr (h.transpose.trans g)
    · exact Or.inr (h.trans g)
    · exact Or.inl ((show Signed A B.transpose by simpa using h.transpose).trans g)

def orient (A : Square n) (s : Bool) : Square n := if s then A.transpose else A

/-- Once the border is chosen, all signs in a normalized image are forced. -/
theorem normalized_equivalent {A H : Square n} (z : Fin n) (h : MatrixEquivalent A H)
    (br : ∀j,H z j=1) (bc : ∀i,H i z=1) :
    ∃ (s : Bool) (p q : Equiv.Perm (Fin n)), ∀ i j,
      H i j=normalize (orient A s) (p z) (q z) (p i) (q j) := by
  obtain ⟨s,h⟩ : ∃s,Signed (orient A s) H := by
    rcases h with h|h
    · exact ⟨false,h⟩
    · exact ⟨true,h⟩
  obtain ⟨p,q,a,b,sa,sb,h⟩ := h
  refine ⟨s,p,q,fun i j => ?_⟩
  let T := orient A s
  have invert (i j) : T (p i) (q j)=a i*b j*H i j := by
    rw [h]
    calc
      _ = (a i*a i)*(b j*b j)*T (p i) (q j) := by rw [square_sign (sa i),square_sign (sb j)]; ring
      _ = _ := by change _=_*(_*T _ _); ring
  change H i j=normalize T (p z) (q z) (p i) (q j)
  simp only [normalize,invert,br,bc,mul_one]
  calc
    _ = (a i*a i)*(b j*b j)*(a z*a z)*(b z*b z)*H i j := by
      rw [square_sign (sa i),square_sign (sb j),square_sign (sa z),square_sign (sb z)]; ring
    _ = _ := by ring

private theorem relabel_of_shared_border {A H J : Square n} (z r c : Fin n)
    (p q p' q' : Equiv.Perm (Fin n)) (hp : p z=r) (hq : q z=c)
    (hp' : p' z=r) (hq' : q' z=c)
    (x : ∀ i j,H i j=normalize A r c (p i) (q j))
    (y : ∀ i j,J i j=normalize A r c (p' i) (q' j)) : Relabel z H J := by
  refine ⟨p'.trans p.symm,q'.trans q.symm,?_,?_,?_⟩
  · simp [hp',←hp]
  · simp [hq',←hq]
  · intro i j
    rw [y,x]
    simp

/-- Among pairwise nonisomorphic bordered designs, every signed-square
class contains at most 2n² of them. The witness returns actual inequivalent
squares, including their indices in the design family. -/
theorem select_classes {k : ℕ} (M : Fin k → Square n) (z : Fin n)
    (br : ∀ i j,M i z j=1) (bc : ∀ i j,M i j z=1)
    (distinct : ∀ i j, i≠j → ¬Relabel z (M i) (M j)) :
    ∃ K : ℕ, ∃ a : Fin K → Fin k, k≤2*n^2*K ∧
      ∀ i j, i≠j → ¬MatrixEquivalent (M (a i)) (M (a j)) := by
  classical
  let st : Setoid (Fin k) := Setoid.comap M ⟨MatrixEquivalent,matrix_equivalence⟩
  let Q := Quotient st
  letI : Fintype Q := Fintype.ofFinite Q
  let f : Fin k → Q := Quotient.mk st
  have rep (i : Fin k) : MatrixEquivalent (M (f i).out) (M i) :=
    Quotient.exact (Quotient.out_eq (f i))
  choose s p q h using fun i => normalized_equivalent z (rep i) (br i) (bc i)
  let code (i : Fin k) : Q × (Bool × Fin n × Fin n) := (f i,s i,p i z,q i z)
  have inj : Function.Injective code := by
    intro i j eq
    have cls := congrArg Prod.fst eq
    have tag := congrArg (fun t : Q × (Bool × Fin n × Fin n) => t.2.1) eq
    have r := congrArg (fun t : Q × (Bool × Fin n × Fin n) => t.2.2.1) eq
    have c := congrArg (fun t : Q × (Bool × Fin n × Fin n) => t.2.2.2) eq
    change f i=f j at cls
    change s i=s j at tag
    change p i z=p j z at r
    change q i z=q j z at c
    by_contra ne
    apply distinct i j ne
    apply relabel_of_shared_border z (p j z) (q j z) (p i) (q i) (p j) (q j) r c rfl rfl _ (h j)
    simpa [r,c,cls,tag] using h i
  let e := (Fintype.equivFin Q).symm
  refine ⟨Fintype.card Q,fun i => (e i).out,?_,?_⟩
  · have le := Fintype.card_le_of_injective code inj
    simpa [pow_two,Nat.mul_assoc,Nat.mul_comm,Nat.mul_left_comm] using le
  · intro i j ne hit
    have eq : (Quotient.mk st (e i).out)=(Quotient.mk st (e j).out) := Quotient.sound hit
    exact ne (e.injective (by simpa [Quotient.out_eq] using eq))

abbrev HadamardSquare (n : ℕ) := {H : Square n // IsHadamard H}

private theorem finite_hadamard_squares : Finite (HadamardSquare n) := by
  classical
  let bits (H : HadamardSquare n) : Fin n → Fin n → Bool := fun i j => decide (H.val i j=1)
  apply Finite.of_injective bits
  intro H J eq
  apply Subtype.ext
  ext i j
  have entry := congrFun (congrFun eq i) j
  change decide (H.val i j=1)=decide (J.val i j=1) at entry
  rcases H.property.2.1 i j with h|h <;> rcases J.property.2.1 i j with g|g <;> simp_all

def classSetoid (n : ℕ) : Setoid (HadamardSquare n) :=
  Setoid.comap Subtype.val ⟨MatrixEquivalent,matrix_equivalence⟩

/-- The number of classes of all real Hadamard matrices at the given order
under signed row and column permutations and transposition. -/
def matrixClassCount (n : ℕ) : ℕ := Nat.card (Quotient (classSetoid n))

theorem family_le_class_count {k : ℕ} (M : Fin k → Square n) (had : ∀i,IsHadamard (M i))
    (distinct : ∀i j,i≠j → ¬MatrixEquivalent (M i) (M j)) : k≤matrixClassCount n := by
  classical
  letI : Finite (HadamardSquare n) := finite_hadamard_squares
  let f (i : Fin k) : Quotient (classSetoid n) := Quotient.mk _ ⟨M i,had i⟩
  have inj : Function.Injective f := by
    intro i j h
    by_contra ne
    exact distinct i j ne (Quotient.exact h)
  simpa [matrixClassCount] using Nat.card_le_card_of_injective f inj

end
end ButsonTowers.ShortIntervalMultiplicity
