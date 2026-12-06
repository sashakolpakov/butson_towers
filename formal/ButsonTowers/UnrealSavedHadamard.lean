import ButsonTowers.UnrealRankRepresentative
import ButsonTowers.Endpoints

/-! The archived integral representative is a signed matrix with its full
Hadamard Gram. The source and the transfer frame use the same indices and
reversal as the independent ternary-rank certificate. -/

namespace ButsonTowers.UnrealRank
open scoped Kronecker
set_option maxRecDepth 20000

private abbrev W := (((Fin 13 × Three) × Three) × Three)
private abbrev Q (M : Matrix FrameIndex FrameIndex ℤ) := M.map (Int.cast : ℤ → ℚ)
private def triplePair : Unreal.Pair W (3*(3*(3*13))) :=
  Unreal.tripled (Unreal.tripled (Unreal.tripled unreal13Pair))

private def savedAxes : SavedIndex ≃ W × FrameIndex where
  toFun := fun ⟨⟨⟨p,q⟩,r⟩,i,f⟩ => (⟨⟨⟨i,p⟩,q⟩,r⟩,f)
  invFun := fun ⟨⟨⟨⟨i,p⟩,q⟩,r⟩,f⟩ => (⟨⟨p,q⟩,r⟩,i,f)
  left_inv _ := rfl
  right_inv _ := rfl

private theorem cast_cInt (i j : Three) : ((cInt i j : ℤ) : ℚ)=Unreal.C i j := by
  fin_cases i <;> fin_cases j <;> decide

private theorem pair_entries (p q : Axis) (i j : Fin 13) :
    let x := (((i,p.1.1),p.1.2),p.2)
    let y := (((j,q.1.1),q.1.2),q.2)
    let s := intSteps (Data.unreal13AInt i j,Data.unreal13BInt i j) p q
    (s.1 : ℚ) = triplePair.A x y ∧ (s.2 : ℚ) = triplePair.B x y := by
  have eye (a b : Three) : (((1 : Matrix Three Three ℤ) a b : ℤ):ℚ)=
      (1 : Matrix Three Three ℚ) a b := by by_cases h : a=b <;> simp [Matrix.one_apply,h]
  simp [intSteps,intStep,triplePair,Unreal.tripled,Unreal.nextA,Unreal.nextB,
    Unreal.J,unreal13Pair,Data.unreal13A,Data.unreal13B,cast_cInt,eye]

private abbrev bulk : Matrix (W × FrameIndex) (W × FrameIndex) ℚ :=
  -(triplePair.A ⊗ₖ Q frameV) + triplePair.B ⊗ₖ Q frameU

private theorem saved_as_bulk : savedRepresentative.map (Int.cast : ℤ → ℚ) =
    bulk.submatrix savedAxes savedAxes := by
  ext ⟨p,i,f⟩ ⟨q,j,g⟩
  obtain ⟨ha,hb⟩ := pair_entries p q i j
  simp only [Matrix.map_apply,saved_entry,Int.cast_add,Int.cast_neg,Int.cast_mul,ha,hb]
  rfl

private theorem disjoint_units (f g : FrameIndex) :
    (Q frameV f g=0 ∧ (Q frameU f g=1 ∨ Q frameU f g= -1)) ∨
    (Q frameU f g=0 ∧ (Q frameV f g=1 ∨ Q frameV f g= -1)) := by
  let i := GoethalsSeidel.channel f.1 g.1
  let x := GoethalsSeidel.entryArgumentAt (-1) f.1 g.1 f.2 g.2
  let k : Fin 8 := ⟨Data.t631CodesFast x.val, Data.codes_bound_sound Data.t631_codes_bound x.val x.val_lt⟩
  have units : ∀ (j : Fin 4) (n : Fin 8),
      (Data.unitCode n.val j=0 ∧
        (deltaColumn (Data.unitCode n.val) j=1 ∨ deltaColumn (Data.unitCode n.val) j= -1)) ∨
      (deltaColumn (Data.unitCode n.val) j=0 ∧
        (Data.unitCode n.val j=1 ∨ Data.unitCode n.val j= -1)) := by decide +kernel
  let d := if GoethalsSeidel.entrySign f.1 g.1=1 then (1:ℤ) else -1
  have dq : (d : ℚ)=1 ∨ (d : ℚ)= -1 := by dsimp only [d]; split <;> norm_num
  change (((d * Data.unitCode k.val i : ℤ):ℚ)=0 ∧
      (((d * deltaColumn (Data.unitCode k.val) i : ℤ):ℚ)=1 ∨
       ((d * deltaColumn (Data.unitCode k.val) i : ℤ):ℚ)= -1)) ∨
      (((d * deltaColumn (Data.unitCode k.val) i : ℤ):ℚ)=0 ∧
      (((d * Data.unitCode k.val i : ℤ):ℚ)=1 ∨ ((d * Data.unitCode k.val i : ℤ):ℚ)= -1))
  rcases units i k with ⟨hv,hu|hu⟩|⟨hu,hv|hv⟩ <;> rcases dq with hd|hd <;>
    simp [hd,hv,hu]

private theorem bulk_sign : IsSignMatrix bulk := by
  intro ⟨j,f⟩ ⟨k,g⟩
  have ha := triplePair.signA j k
  have hb := triplePair.signB j k
  rcases disjoint_units f g with ⟨hv,hu|hu⟩|⟨hu,hv|hv⟩ <;>
    rcases ha with ha|ha <;> rcases hb with hb|hb <;>
    simp only [bulk,Matrix.add_apply,Matrix.neg_apply,Matrix.kroneckerMap_apply,ha,hb,hu,hv] <;> norm_num

private theorem bulk_gram : bulk * bulk.transpose = (885924:ℚ) • 1 := by
  let φ : Matrix FrameIndex FrameIndex ℤ →+* Matrix FrameIndex FrameIndex ℚ :=
    (Int.castRingHom ℚ).mapMatrix
  have u : Q frameU * (Q frameU).transpose=(1893:ℚ) • 1 := by
    change φ frameU * φ frameU.transpose=_
    rw [← map_mul,frameU_gram,map_nsmul,map_one]
    exact (Nat.cast_smul_eq_nsmul ℚ 1893 _).symm
  have v : Q frameV * (Q frameV).transpose=(631:ℚ) • 1 := by
    change φ frameV * φ frameV.transpose=_
    rw [← map_mul,frameV_gram,map_nsmul,map_one]
    exact (Nat.cast_smul_eq_nsmul ℚ 631 _).symm
  have uv : Q frameV * (Q frameU).transpose= -(Q frameU * (Q frameV).transpose) := by
    have eq := congrArg φ frame_cross
    change φ (frameU*frameV.transpose+frameV*frameU.transpose)=φ 0 at eq
    rw [map_add,map_mul,map_mul,map_zero] at eq
    change φ frameV * φ frameU.transpose = -(φ frameU * φ frameV.transpose)
    rw [eq_neg_iff_add_eq_zero,add_comm]; exact eq
  let A := triplePair.A
  let B := triplePair.B
  have ab : A*B.transpose=B*A.transpose := triplePair.amicable
  have norm : A*A.transpose+(3:ℚ) • (B*B.transpose)=(1404:ℚ) • 1 := by
    convert triplePair.norm using 1
    norm_num
  change (-(A ⊗ₖ Q frameV)+B ⊗ₖ Q frameU)*(-(A ⊗ₖ Q frameV)+B ⊗ₖ Q frameU).transpose=_
  simp only [Matrix.transpose_add,Matrix.transpose_neg,transpose_tensor,add_mul,mul_add,
    neg_mul,mul_neg,← Matrix.mul_kronecker_mul,v,u,uv,ab]
  have h := congrArg (fun X : Matrix W W ℚ => X ⊗ₖ (1 : Matrix FrameIndex FrameIndex ℚ)) norm
  simp only [Matrix.add_kronecker, Matrix.smul_kronecker,Matrix.one_kronecker_one] at h
  simp only [Matrix.kronecker_smul]
  ext i j
  have he := congrArg (fun M : Matrix (W × FrameIndex) (W × FrameIndex) ℚ => M i j) h
  simp only [Matrix.add_apply,Matrix.smul_apply,smul_eq_mul,Matrix.neg_apply,Matrix.kroneckerMap_apply] at he ⊢
  linear_combination 631*he

/-- The signed integer matrix whose ternary rank is 246090 is a real Hadamard
matrix on the archived trit, seed and T631 coordinates. -/
theorem saved_isHadamard : IsHadamard (savedRepresentative.map (Int.cast : ℤ → ℚ)) := by
  rw [saved_as_bulk]
  apply hadamard_reindex _ _ ⟨Fintype.card_pos,bulk_sign,?_⟩
  rw [bulk_gram]
  norm_num [W,FrameIndex,Three,Fintype.card_prod,ZMod.card]

end ButsonTowers.UnrealRank
