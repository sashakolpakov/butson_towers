import ButsonTowers.PaleyOrders

/-! Deleting zero from the skew quadratic-character core leaves two equal
halves, indexed by squares and nonsquares. -/
namespace ButsonTowers.PaleyPairedCore
open PaleyOrders
variable {F : Type} [Field F] [Fintype F] [DecidableEq F]

private abbrev Class (F : Type) [Field F] [Fintype F] [DecidableEq F] (s : ℤ) :=
  {x : F // quadraticChar F x = s}

private theorem split_sum (f : F → ℤ) :
    ∑ y, f y = f 0 + (∑ y : Class F 1, f y) + (∑ y : Class F (-1), f y) := by
  classical
  have expand (s : ℤ) : (∑ y : Class F s, f y) =
      ∑ y : F, if quadraticChar F y=s then f y else 0 := by
    rw [← Finset.sum_filter]
    exact (Finset.sum_subtype _ (by intro t; simp) f).symm
  rw [expand, expand, show f 0 = ∑ y : F, if y=0 then f y else 0 by simp,
    ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro y _
  by_cases hy : y=0
  · simp [hy]
  · rcases quadraticChar_dichotomy hy with h|h <;> simp [h,hy]

private theorem class_sizes {n : ℕ} (hc : ringChar F ≠ 2) (hn : Fintype.card F=2*n+1) :
    Fintype.card (Class F 1) = n ∧ Fintype.card (Class F (-1)) = n := by
  have h1 := split_sum (F:=F) (fun _ => 1)
  have hχ := split_sum (F:=F) (quadraticChar F)
  have hp (y : Class F 1) : quadraticChar F y = 1 := y.property
  have hm (y : Class F (-1)) : quadraticChar F y = -1 := y.property
  simp [hn] at h1
  simp only [quadraticChar_sum_zero hc, quadraticChar_zero, hp, hm,
    Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one, mul_neg, zero_add] at hχ
  omega

theorem field_core {n : ℕ} (hn : Fintype.card F=2*n+1) (hmod : Fintype.card F % 4=3) :
    ∃ Q : Matrix (Fin 2 × Fin n) (Fin 2 × Fin n) ℚ,
      (∀ i, Q i i=0) ∧
      (∀ i j, i≠j → Q i j=1 ∨ Q i j= -1) ∧
      (∀ i j, (Q*Q.transpose) i j =
        (if i=j then (Fintype.card F : ℚ) else 0) - (if i.1=j.1 then 2 else 0)) ∧
      (∀ i b, ∑ k : Fin n, Q i (b,k) = !![0,1;-1,0] i.1 b) := by
  classical
  have hc : ringChar F ≠ 2 := fun h => by
    have hv := FiniteField.even_card_of_char_two h
    omega
  have hneg : quadraticChar F (-1) = -1 :=
    quadraticChar_neg_one_iff_not_isSquare.mpr (by simpa [FiniteField.isSquare_neg_one_iff] using hmod)
  obtain ⟨hplus,hminus⟩ := class_sizes hc hn
  let ep := (Fintype.equivFinOfCardEq hplus).symm
  let em := (Fintype.equivFinOfCardEq hminus).symm
  let v (i : Fin 2 × Fin n) : F := if i.1=0 then ↑(ep i.2) else ↑(em i.2)
  have cp (k : Fin n) : quadraticChar F (v (0,k))=1 := by
    simpa [v] using (ep k).property
  have cm (k : Fin n) : quadraticChar F (v (1,k))= -1 := by
    simpa [v] using (em k).property
  have cv (i : Fin 2 × Fin n) : quadraticChar F (v i) = if i.1=0 then 1 else -1 := by
    obtain ⟨b,k⟩ := i
    by_cases hb : b=0
    · subst b; exact cp k
    · have h1 : b=1 := by omega
      subst b; exact cm k
  have nz (i : Fin 2 × Fin n) : v i ≠ 0 := by
    intro he
    have hh := cv i
    rw [he,quadraticChar_zero] at hh
    split_ifs at hh <;> omega
  have vinj : Function.Injective v := by
    rintro ⟨b,k⟩ ⟨c,l⟩ he
    fin_cases b <;> fin_cases c
    · have hh : ep k = ep l := Subtype.ext (by simpa [v] using he)
      simp [ep.injective hh]
    · have hh := congrArg (quadraticChar F) he
      change quadraticChar F (v (0,k))=quadraticChar F (v (1,l)) at hh
      rw [cp,cm] at hh; contradiction
    · have hh := congrArg (quadraticChar F) he
      change quadraticChar F (v (1,k))=quadraticChar F (v (0,l)) at hh
      rw [cm,cp] at hh; contradiction
    · have hh : em k = em l := Subtype.ext (by simpa [v] using he)
      simp [em.injective hh]
  have sum_all (f : F → ℤ) : ∑ y, f y =
      f 0 + (∑ k : Fin n, f (v (0,k))) + (∑ k : Fin n, f (v (1,k))) := by
    simpa [v, ep.sum_comp (fun y : Class F 1 => f y),
      em.sum_comp (fun y : Class F (-1) => f y)] using split_sum f
  let g (i : Fin 2 × Fin n) (y : F) : ℤ := quadraticChar F (y-v i)
  have g0 (i : Fin 2 × Fin n) : g i 0 = -quadraticChar F (v i) := by
    change quadraticChar F (0-v i) = _
    rw [zero_sub, show -v i=(-1)*v i by ring, map_mul, hneg, neg_one_mul]
  let Q : Matrix (Fin 2 × Fin n) (Fin 2 × Fin n) ℚ := fun i j => (g i (v j) : ℚ)
  refine ⟨Q, ?_, ?_, ?_, ?_⟩
  · intro i
    simp [Q,g]
  · intro i j h
    change ((quadraticChar F (v j-v i) : ℤ) : ℚ)=1 ∨ ((quadraticChar F (v j-v i) : ℤ) : ℚ)= -1
    exact_mod_cast quadraticChar_dichotomy (sub_ne_zero.mpr (fun he => h (vinj he.symm)))
  · intro i j
    have hh := sum_all (fun y => g i y * g j y)
    have hcorr := translated_correlation hc (v i) (v j)
    change (∑ y, g i y * g j y) = _ at hcorr
    rw [hcorr, g0, g0, neg_mul_neg] at hh
    have heq : v i=v j ↔ i=j := vinj.eq_iff
    simp only [heq] at hh
    have hprod : quadraticChar F (v i) * quadraticChar F (v j) =
        (if i.1=j.1 then 2 else 0)-1 := by
      rw [cv,cv]
      split_ifs <;> omega
    rw [hprod] at hh
    have hi : (∑ k : Fin 2 × Fin n, g i (v k) * g j (v k)) =
        (if i=j then (Fintype.card F : ℤ) else 0) - (if i.1=j.1 then 2 else 0) := by
      rw [Fintype.sum_prod_type, Fin.sum_univ_two]
      linarith only [hh]
    change (∑ k : Fin 2 × Fin n, (g i (v k) : ℚ) * (g j (v k) : ℚ)) = _
    exact_mod_cast hi
  · intro i b
    have hs := sum_all (g i)
    have hsum : ∑ y, g i y = 0 := (translated_sum (v i)).trans (quadraticChar_sum_zero hc)
    rw [hsum, g0] at hs
    have hw := sum_all (fun y => g i y * quadraticChar F y)
    have hw' := translated_correlation hc (v i) 0
    simp only [sub_zero, if_neg (nz i), zero_sub] at hw'
    change (∑ y, g i y * quadraticChar F y) = -1 at hw'
    simp only [hw',quadraticChar_zero,mul_zero,zero_add,cp,cm,mul_one,mul_neg,
      Finset.sum_neg_distrib] at hw
    let P := ∑ k : Fin n, g i (v (0,k))
    let M := ∑ k : Fin n, g i (v (1,k))
    change 0 = -quadraticChar F (v i) + P + M at hs
    change -1 = P + -M at hw
    rw [cv] at hs
    have ha : P = if i.1=0 then 0 else -1 := by split_ifs at hs ⊢ <;> omega
    have hb : M = if i.1=0 then 1 else 0 := by split_ifs at hs ⊢ <;> omega
    have hi : (∑ k : Fin n, g i (v (b,k))) = (!![0,1;-1,0] i.1 b : ℤ) := by
      by_cases h : b=0
      · subst b
        refine ha.trans ?_
        obtain ⟨c,l⟩ := i
        fin_cases c <;> rfl
      · have h1 : b=1 := by omega
        subst b
        refine hb.trans ?_
        obtain ⟨c,l⟩ := i
        fin_cases c <;> rfl
    have castEntry : ((!![0,1;-1,0] i.1 b : ℤ) : ℚ) = !![0,1;-1,0] i.1 b := by
      obtain ⟨c,l⟩ := i
      fin_cases c <;> fin_cases b <;> rfl
    rw [← castEntry]
    change (∑ k : Fin n, (g i (v (b,k)) : ℚ)) = _
    exact_mod_cast hi

theorem prime_core {q n : ℕ} (hq : q.Prime) (hn : q=2*n+1) (hmod : q%4=3) :
    ∃ Q : Matrix (Fin 2 × Fin n) (Fin 2 × Fin n) ℚ,
      (∀ i, Q i i=0) ∧
      (∀ i j, i≠j → Q i j=1 ∨ Q i j= -1) ∧
      (∀ i j, (Q*Q.transpose) i j = (if i=j then (q:ℚ) else 0) - (if i.1=j.1 then 2 else 0)) ∧
      (∀ i b, ∑ k : Fin n, Q i (b,k) = !![0,1;-1,0] i.1 b) := by
  letI : Fact q.Prime := ⟨hq⟩
  simpa using field_core (F:=ZMod q) (n:=n) (by simpa using hn) (by simpa using hmod)

end ButsonTowers.PaleyPairedCore
