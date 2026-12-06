import ButsonTowers.SixthRootField
import ButsonTowers.UnrealRankRepresentative
import ButsonTowers.Endpoints
import ButsonTowers.ScalarFrame
import Mathlib.Algebra.BigOperators.Field

namespace ButsonTowers.SixthRootField
open Matrix UnrealRank

private abbrev castFrame : Matrix FrameIndex FrameIndex ℤ →+* Mat FrameIndex :=
  (Int.castRingHom ℚ).mapMatrix

def P : Mat FrameIndex := castFrame frameU - castFrame frameV
def Q : Mat FrameIndex := castFrame frameU + castFrame frameV

private theorem cast_gram {A : Matrix FrameIndex FrameIndex ℤ} {k : ℕ}
    (h : A*A.transpose=k • 1) : castFrame A * (castFrame A).transpose=(k:ℚ) • 1 := by
  change castFrame A * castFrame A.transpose=_
  rw [← map_mul, h, map_nsmul, map_one]
  exact (Nat.cast_smul_eq_nsmul ℚ k _).symm

theorem frame_identities :
    P*P.transpose=(2524:ℚ) • 1 ∧ Q*Q.transpose=(2524:ℚ) • 1 ∧
    P*Q.transpose+Q*P.transpose=(2524:ℚ) • 1 := by
  have u := cast_gram frameU_gram
  have v := cast_gram frameV_gram
  have mixed := congrArg castFrame frame_cross
  change castFrame (frameU*frameV.transpose+frameV*frameU.transpose)=castFrame 0 at mixed
  rw [map_add,map_mul,map_mul,map_zero] at mixed
  change castFrame frameU*(castFrame frameV).transpose+
    castFrame frameV*(castFrame frameU).transpose=0 at mixed
  have cross : castFrame frameU*(castFrame frameV).transpose = -(castFrame frameV*(castFrame frameU).transpose) := (eq_neg_iff_add_eq_zero).2 mixed
  simp only [P,Q,Matrix.transpose_add,Matrix.transpose_sub,add_mul,mul_add,sub_mul,mul_sub,u,v,cross]
  constructor
  · module
  constructor <;> module

theorem frame_signs : IsSignMatrix P ∧ IsSignMatrix Q := by
  have h (f g : FrameIndex) : (P f g = 1 ∨ P f g = -1) ∧ (Q f g=1 ∨ Q f g= -1) := by
    let i := GoethalsSeidel.channel f.1 g.1
    let x := GoethalsSeidel.entryArgumentAt (-1) f.1 g.1 f.2 g.2
    let k : Fin 8 := ⟨Data.t631CodesFast x.val, Data.codes_bound_sound Data.t631_codes_bound x.val x.val_lt⟩
    have core : ∀ (k : Fin 8) (i : Fin 4), let v := Data.unitCode k.val i
      let u := deltaColumn (Data.unitCode k.val) i
      (u-v=1 ∨ u-v= -1) ∧ (u+v=1 ∨ u+v= -1) := by decide +kernel
    let s : ℤ := if GoethalsSeidel.entrySign f.1 g.1=1 then 1 else -1
    have sign : s=1 ∨ s= -1 := by dsimp [s]; split <;> simp
    suffices hI : ((s * deltaColumn (Data.unitCode k.val) i - s * Data.unitCode k.val i = 1 ∨
        s * deltaColumn (Data.unitCode k.val) i - s * Data.unitCode k.val i = -1) ∧
      (s * deltaColumn (Data.unitCode k.val) i + s * Data.unitCode k.val i = 1 ∨
        s * deltaColumn (Data.unitCode k.val) i + s * Data.unitCode k.val i = -1)) by
      change ((↑(s * deltaColumn (Data.unitCode k.val) i) - ↑(s * Data.unitCode k.val i) : ℚ) = 1 ∨
        (↑(s * deltaColumn (Data.unitCode k.val) i) - ↑(s * Data.unitCode k.val i) : ℚ) = -1) ∧
        ((↑(s * deltaColumn (Data.unitCode k.val) i) + ↑(s * Data.unitCode k.val i) : ℚ) = 1 ∨
        (↑(s * deltaColumn (Data.unitCode k.val) i) + ↑(s * Data.unitCode k.val i) : ℚ) = -1)
      exact_mod_cast hI
    rcases core k i with ⟨ha|ha,hb|hb⟩ <;> rcases sign with hs|hs <;> rw [← mul_sub,← mul_add,ha,hb,hs] <;> norm_num
  exact ⟨fun f g => (h f g).1, fun f g => (h f g).2⟩

abbrev S := SixthRootPair.imaginaryAction P Q 2524

theorem frame_square : S*S=(-3:ℚ) • 1 :=
  SixthRootPair.imaginaryAction_square _ _ _ (by norm_num) frame_identities.1
    frame_identities.2.1 frame_identities.2.2

theorem frame_skew : S.transpose= -S :=
  SixthRootPair.imaginaryAction_transpose _ _ _ (by norm_num) frame_identities.2.2

abbrev rho := representation S frame_square

theorem rho_zeta_P : rho zeta * P = Q := by
  rw [rho, zeta_action P Q 2524 (by norm_num) frame_identities.1 frame_identities.2.1 frame_identities.2.2]
  exact SixthRootPair.action_mul_left _ _ _ (by norm_num) frame_identities.1

theorem frame_dimension : letI := vectorModule S frame_square
    Module.finrank K (FrameIndex → ℚ) = 1262 := by
  letI := vectorModule S frame_square
  have dim := vector_dimension S frame_square
  norm_num [FrameIndex,Fintype.card_prod, ZMod.card] at dim
  omega

/-- One entry of ζ⁻¹(A+ξB)/2, spelled out in the basis 1,ξ. -/
def entry (a b : ℚ) : K := star zeta * ⟨a/2,b/2⟩

theorem entry_alphabet {a b : ℚ} (ha : a=1 ∨ a= -1) (hb : b=1 ∨ b= -1) :
    entry a b=1 ∨ entry a b=zeta ∨ entry a b= -1 ∨ entry a b= -zeta := by
  rcases ha with rfl|rfl <;> rcases hb with rfl|rfl <;> decide +kernel

theorem entry_block {a b : ℚ} (ha : a=1 ∨ a= -1) (hb : b=1 ∨ b= -1) :
    rho (entry a b)*P = if a=b then a • P else b • Q := by
  have values : entry 1 1=1 ∧ entry 1 (-1)= -zeta ∧ entry (-1) 1=zeta ∧ entry (-1) (-1)= -1 := by
    decide +kernel
  rcases values with ⟨p,q,r,t⟩
  rcases ha with rfl|rfl <;> rcases hb with rfl|rfl <;> norm_num [p,q,r,t,rho_zeta_P]

/-- In the archived coordinates the field block reduces to bU−aV, even for
arbitrary rational a,b. -/
theorem entry_bulk (a b : ℚ) : rho (entry a b)*P = b • castFrame frameU - a • castFrame frameV := by
  have linear : entry a b = ((a+b)/2) • (1:K) + ((b-a)/2) • zeta := by
    apply QuadraticAlgebra.ext <;>
      simp only [entry,zeta,QuadraticAlgebra.re_mul, QuadraticAlgebra.im_mul,
        QuadraticAlgebra.re_star,QuadraticAlgebra.im_star,QuadraticAlgebra.re_add,
        QuadraticAlgebra.im_add,QuadraticAlgebra.re_smul,QuadraticAlgebra.im_smul,
        QuadraticAlgebra.re_one,QuadraticAlgebra.im_one,smul_eq_mul] <;> ring
  rw [linear,map_add,map_smul,map_smul,map_one,add_mul,Matrix.smul_mul,Matrix.smul_mul,one_mul,rho_zeta_P]
  unfold P Q
  simp only [smul_sub,smul_add]
  module

/-- Literal identification of the third scalar iterate with the integer entries
used by the order-885924 ternary-rank proof. -/
theorem saved_field_entry (p q : Axis) (i j : Fin 13) (f g : FrameIndex) :
    let s := intSteps (Data.unreal13AInt i j,Data.unreal13BInt i j) p q
    (savedRepresentative (p,i,f) (q,j,g) : ℚ) = (rho (entry s.1 s.2)*P) f g := by
  rw [saved_entry]
  dsimp only
  rw [entry_bulk]
  simp only [Int.cast_add,Int.cast_neg,Int.cast_mul,Matrix.sub_apply,Matrix.smul_apply,smul_eq_mul]
  change _ = _ * (frameU f g : ℚ) - _ * (frameV f g : ℚ)
  ring

private theorem entry_product (a b c e : ℚ) :
    entry a b * star (entry c e) =
      (⟨(a*c+3*b*e)/4,(b*c-a*e)/4⟩ : K) := by
  apply QuadraticAlgebra.ext <;> simp [entry,zeta] <;> ring

/-- An arbitrary signed amicable pair of the manuscript's norm gives the literal
four-letter sixth-root source with its Gram in the quadratic field. -/
theorem source_gram {ι : Type} [Fintype ι] [DecidableEq ι] {n : ℚ}
    (T : Unreal.Pair ι n) (i j : ι) :
    ∑ k, entry (T.A i k) (T.B i k) * star (entry (T.A j k) (T.B j k)) =
      algebraMap ℚ K (if i=j then n else 0) := by
  have norm := congrFun (congrFun T.norm i) j
  have amic := congrFun (congrFun T.amicable i) j
  simp only [Matrix.mul_apply,Matrix.transpose_apply,Matrix.add_apply,Matrix.smul_apply,smul_eq_mul,
    Matrix.one_apply] at norm amic
  simp only [entry_product]
  apply QuadraticAlgebra.ext
  · change QuadraticAlgebra.reₗ (-3:ℚ) 0 (∑ k, _) = _
    simp only [map_sum,QuadraticAlgebra.reₗ_apply, ← Finset.sum_div, Finset.sum_add_distrib,
      mul_assoc, ← Finset.mul_sum]
    change _ = if i=j then n else 0
    split <;> rename_i he <;> simp [he] at norm ⊢ <;> linarith
  · change QuadraticAlgebra.imₗ (-3:ℚ) 0 (∑ k, _) = _
    simp only [map_sum,QuadraticAlgebra.imₗ_apply, ← Finset.sum_div, Finset.sum_sub_distrib]
    change _ = 0
    rw [amic]; ring

def fourLetters (z : K) : Prop := z=1 ∨ z=zeta ∨ z= -1 ∨ z= -zeta

/-- The four-letter condition is sufficient in every source order. -/
theorem transfer {ι : Type} [Fintype ι] [DecidableEq ι] [Nonempty ι] (N : Matrix ι ι K)
    (letters : ∀ i j, fourLetters (N i j))
    (gram : ∀ i j, ∑ k, N i k * star (N j k)=algebraMap ℚ K
      (if i=j then (Fintype.card ι:ℚ) else 0)) : IsHadamard (framedMatrix rho P N) := by
  apply framed_matrix_hadamard rho (representation_star S frame_square frame_skew) P N
    2524 (Fintype.card ι) frame_identities.1 gram
  · intro i j f g
    rcases letters i j with h|h|h|h <;> rw [h] <;> simp only [map_neg,map_one,one_mul,neg_mul,rho_zeta_P]
    · exact frame_signs.1 f g
    · exact frame_signs.2 f g
    · rcases frame_signs.1 f g with e|e <;> simp [e]
    · rcases frame_signs.2 f g with e|e <;> simp [e]
  · simp [Fintype.card_prod,FrameIndex,ZMod.card]; ring

def threeSource : Matrix (Fin 3) (Fin 3) K := fun i j => if i=j then -1 else zeta

/-- The literal three-by-three field matrix gives the sixth-root representative of order 7572. -/
theorem three_source_hadamard : IsHadamard (framedMatrix rho P threeSource) := by
  apply transfer
  · intro i j; by_cases h : i=j <;> simp [threeSource,fourLetters,h]
  · decide +kernel

theorem zeta_square_P : rho (zeta^2)*P = Q-P := by
  have relation : zeta^2=zeta-1 := by decide +kernel
  rw [relation,map_sub,map_one,sub_mul,one_mul,rho_zeta_P]

theorem zeta_square_nonflat (i j : FrameIndex) :
    (rho (zeta^2)*P) i j ≠ 1 ∧ (rho (zeta^2)*P) i j ≠ -1 := by
  rw [zeta_square_P,Matrix.sub_apply]
  rcases frame_signs.1 i j with hp|hp <;> rcases frame_signs.2 i j with hq|hq <;> norm_num [hp,hq]

/-- Each failing ζ² block has exactly 631 entries of magnitude two per row. -/
theorem zeta_square_row_weight (i : FrameIndex) :
    (Finset.univ.filter (fun j => (rho (zeta^2)*P) i j ≠ 0)).card=631 := by
  classical
  rw [zeta_square_P]
  have gram : (Q-P)*(Q-P).transpose = (2524:ℚ) • 1 := by
    calc
      _ = Q*Q.transpose + P*P.transpose - (P*Q.transpose+Q*P.transpose) := by
        rw [Matrix.transpose_sub,sub_mul,mul_sub,mul_sub]; abel
      _ = _ := by rw [frame_identities.1,frame_identities.2.1,frame_identities.2.2]; abel
  have sq (j : FrameIndex) : ((Q-P) i j)*((Q-P) i j) =
      if (Q-P) i j ≠ 0 then (4:ℚ) else 0 := by
    rcases frame_signs.1 i j with hp|hp <;> rcases frame_signs.2 i j with hq|hq <;>
      norm_num [Matrix.sub_apply,hp,hq]
  have sum := congrFun (congrFun gram i) i
  simp only [Matrix.mul_apply,Matrix.transpose_apply,Matrix.smul_apply,smul_eq_mul,
    Matrix.one_apply_eq,mul_one,sq,← Finset.sum_filter] at sum
  rw [Finset.sum_const,nsmul_eq_mul] at sum
  exact_mod_cast (show ((((Finset.univ.filter (fun j => (Q-P) i j ≠ 0)).card : ℕ):ℚ))=631 by linarith)

/-- This is the paper's scalar-frame realization for each tripling index. -/
theorem cubic_hadamard (r : ℕ) :
    let T := Unreal.tower unreal13Pair r
    IsHadamard (framedMatrix rho P (fun i j => entry (T.A i j) (T.B i j))) := by
  let T := Unreal.tower unreal13Pair r
  let I := SpenceMatrix.FamilyIndex (Fin 13) (Fin 3) r
  have hc : Fintype.card I = 13*3^r := by simp [I,SpenceMatrix.family_card]
  haveI : Nonempty I := Fintype.card_pos_iff.mp (by rw [hc]; positivity)
  apply framed_matrix_hadamard rho (representation_star S frame_square frame_skew) P _
    2524 (13*3^r) frame_identities.1 (source_gram T)
  · intro i j f g
    have ha := T.signA i j
    have hb := T.signB i j
    rw [entry_block ha hb]
    rcases ha with ha|ha <;> rcases hb with hb|hb <;>
      rcases frame_signs.1 f g with hp|hp <;> rcases frame_signs.2 f g with hq|hq <;>
      norm_num [ha,hb,hp,hq]
  · change _ = ((Fintype.card (I × FrameIndex):ℕ):ℚ)
    simp [Fintype.card_prod,hc,FrameIndex,ZMod.card]; ring

end ButsonTowers.SixthRootField
