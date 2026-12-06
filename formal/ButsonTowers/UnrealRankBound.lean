import ButsonTowers.UnrealRankLocal
import ButsonTowers.UnrealRankLinear
import ButsonTowers.Data.Unreal13
import ButsonTowers.SkewRank

/-! A strict bound on the mod-three rank of the actual three-times-tripled
scalar representative. The proof needs only the isotropy of the frame sum.
It uses a change of coordinates on 27 rows and never constructs the large
matrix for evaluation. -/

namespace ButsonTowers.UnrealRank
open scoped Kronecker
variable {ι κ : Type} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]

abbrev Index (ι κ : Type) := Axis × (ι × κ)

def assembled (D : Fin 4 → Local) (A B : Matrix ι ι F) (X Y : Matrix κ κ F) :
    Matrix (Index ι κ) (Index ι κ) F :=
  D 0 ⊗ₖ (A ⊗ₖ X) + D 1 ⊗ₖ (B ⊗ₖ X) + D 2 ⊗ₖ (A ⊗ₖ Y) + D 3 ⊗ₖ (B ⊗ₖ Y)

private theorem restore_assembled (A B : Matrix ι ι F) (X Y : Matrix κ κ F) :
    (undo ⊗ₖ (1 : Matrix (ι×κ) (ι×κ) F)) * assembled reduced A B X Y = assembled raw A B X Y := by
  simp only [assembled,Matrix.mul_add,←Matrix.mul_kronecker_mul,Matrix.one_mul,restore]

private def weight (D : Fin 4 → Local) (A B : Matrix ι ι F) (k l : Fin 4)
    (p q : Axis) (i j : ι) : F := D k p q*A i j+D l p q*B i j

omit [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ] in
private theorem assembled_apply (D : Fin 4 → Local) (A B : Matrix ι ι F) (X Y : Matrix κ κ F)
    (p q : Axis) (i j : ι) (f g : κ) :
    assembled D A B X Y (p,(i,f)) (q,(j,g)) =
      weight D A B 0 1 p q i j*X f g + weight D A B 2 3 p q i j*Y f g := by
  simp [assembled,weight]
  ring

theorem rank_bound (A B : Matrix ι ι F) (X Y : Matrix κ κ F) :
    (assembled raw A B X Y).rank ≤
      7*(Fintype.card ι*Fintype.card κ) + 10*Fintype.card ι*Y.rank := by
  classical
  obtain ⟨U,V,fac⟩ := rank_factorization Y
  let H := assembled reduced A B X Y
  let G := weight reduced A B 2 3
  let First := Primary × (ι×κ)
  let Extra := (Secondary × ι) × Fin Y.rank
  let f (x : Index ι κ) (t : First) : F := if h : primary x.1 then
    (if ((⟨x.1,h⟩,x.2) : First)=t then 1 else 0) else 0
  let g (x : Index ι κ) (t : Extra) : F := if h : secondary x.1 then
    (if ((⟨x.1,h⟩,x.2.1) : Secondary×ι)=t.1 then U x.2.2 t.2 else 0) else 0
  let first (t : First) (y : Index ι κ) := H (t.1.val,t.2) y
  let extra (t : Extra) (y : Index ι κ) := G t.1.1.val y.1 t.1.2 y.2.1 * V t.2 y.2.2
  let left : Matrix (Index ι κ) (First ⊕ Extra) F := fun x => Sum.elim (f x) (g x)
  let right : Matrix (First ⊕ Extra) (Index ι κ) F := Sum.elim first extra
  have primary_sum (p : Axis) (i : ι) (k : κ) (y : Index ι κ) :
      (∑ t : First, f (p,(i,k)) t*first t y) =
        if primary p then H (p,(i,k)) y else 0 := by
    by_cases h : primary p
    · let t₀ : First := (⟨p,h⟩,i,k)
      rw [Finset.sum_eq_single t₀]
      · simp [f,first,h,t₀]
      · intro t _ ne
        have neq : (⟨p,h⟩,i,k) ≠ t := ne.symm
        simp [f,h,neq]
      · simp
    · simp [f,h]
  have extra_sum (p q : Axis) (i j : ι) (k l : κ) :
      (∑ t : Extra, g (p,(i,k)) t*extra t (q,(j,l))) =
        if secondary p then G p q i j*Y k l else 0 := by
    by_cases h : secondary p
    · simp only [Extra,Fintype.sum_prod_type,g,extra,h,dif_pos,ite_mul,zero_mul,
        Finset.sum_ite_irrel,Finset.sum_const_zero,Finset.sum_ite_eq,Finset.mem_univ,
        if_true]
      have cell := congrArg (fun M : Matrix κ κ F => M k l) fac
      change (U*V) k l = Y k l at cell
      rw [←cell,Matrix.mul_apply,Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro t _
      ring
    · simp [g,h]
  have product : left*right=H := by
    ext ⟨p,i,k⟩ ⟨q,j,l⟩
    simp only [Matrix.mul_apply,left,right,Fintype.sum_sum_type,Sum.elim_inl,Sum.elim_inr,
      primary_sum,extra_sum]
    by_cases hp : primary p
    · have hs : secondary p=false := by simp [secondary,hp]
      simp [hp,hs]
    · have hpf := Bool.eq_false_iff.mpr hp
      obtain ⟨z0,z1⟩ := primary_support p q hpf
      by_cases hs : secondary p
      · simp [hp,hs,H,G,assembled_apply,weight,z0,z1]
      · obtain ⟨z2,z3⟩ := total_support p q hpf (Bool.eq_false_iff.mpr hs)
        simp [hp,hs,H,assembled_apply,weight,z0,z1,z2,z3]
  calc
    (assembled raw A B X Y).rank ≤ H.rank := by
      rw [←restore_assembled]
      exact Matrix.rank_mul_le_right _ _
    _ ≤ Fintype.card (First ⊕ Extra) := by
      rw [←product]
      exact (Matrix.rank_mul_le_left _ _).trans (Matrix.rank_le_card_width _)
    _ = _ := by simp [First,Extra,Fintype.card_prod,axis_counts.1,axis_counts.2]

/-- On the admitted palette the four sign pairs (+,+), (-,+), (-,-),
(+,-) select P, Q, -P, -Q. -/
theorem palette (p q : F) :
    let x := (p-q)/2
    let y := (p+q)/2
    x+y=p ∧ -x+y=q ∧ -x-y= -p ∧ x-y= -q := by
  revert p q
  decide +kernel

/-- The saved exponent recipe, in the axis order (three trits, seed,
frame). Passing back to the original seed/trit order is a reindexing. -/
def printedEndpoint (P Q : Matrix κ κ F) : Matrix (Index (Fin 13) κ) (Index (Fin 13) κ) F :=
  fun (p,(i,f)) (q,(j,g)) =>
    let ab := threeSteps (Data.unreal13AInt i j : F) (Data.unreal13BInt i j : F) p q
    ab.1*((P f g-Q f g)/2)+ab.2*((P f g+Q f g)/2)

omit [Fintype κ] [DecidableEq κ] in
theorem printed_eq (P Q : Matrix κ κ F) :
    printedEndpoint P Q = assembled raw
      (Data.unreal13AInt.map (Int.cast : ℤ → F)) (Data.unreal13BInt.map (Int.cast : ℤ → F))
      ((2:F)⁻¹ • (P-Q)) ((2:F)⁻¹ • (P+Q)) := by
  ext ⟨p,i,f⟩ ⟨q,j,g⟩
  rw [printedEndpoint,threeSteps_eq,assembled_apply]
  simp [weight,div_eq_mul_inv,Matrix.map_apply]
  ring

theorem printed_rank_885924 (P Q : Matrix κ κ F) (hc : Fintype.card κ=2524)
    (isotropic : (P+Q)*(P+Q).transpose=0) :
    (printedEndpoint P Q).rank ≤ 393744 := by
  have half := Matrix.rank_add_rank_le_card_of_mul_eq_zero isotropic
  rw [Matrix.rank_transpose,hc] at half
  have scaling : ((2:F)⁻¹ • (P+Q)).rank ≤ (P+Q).rank := by
    simpa only [Matrix.smul_mul,Matrix.one_mul] using
      Matrix.rank_mul_le_right ((2:F)⁻¹ • (1 : Matrix κ κ F)) (P+Q)
  rw [printed_eq]
  have bound := rank_bound
    (Data.unreal13AInt.map (Int.cast : ℤ → F)) (Data.unreal13BInt.map (Int.cast : ℤ → F))
    ((2:F)⁻¹ • (P-Q)) ((2:F)⁻¹ • (P+Q))
  rw [hc,Fintype.card_fin] at bound
  omega

end ButsonTowers.UnrealRank
