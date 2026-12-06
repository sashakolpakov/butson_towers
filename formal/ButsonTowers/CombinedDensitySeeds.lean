import ButsonTowers.WilliamsonFamilyProduct
import ButsonTowers.TwoSourceDensity
import ButsonTowers.CombinedPrimeDoublings
import ButsonTowers.MultiplicativeSeeds
import ButsonTowers.DensityNegaperiodic631

namespace ButsonTowers.MultiplicativeOrders

theorem combined_design_orders (words : DensityNegacyclic.ClassicalWordNG) :
    (∀ n ∈ combinedFamily 631, HadamardExists n) ∧
    (∀ n ∈ combinedDoublings 631, HadamardExists n) := by
  have base : ∀ n ∈ combinedFamily 631, HadamardExists n := by
    rintro n (h|⟨p,e,hp,he,hm,rfl⟩)
    · exact first_design_order h
    · exact DensityNegacyclic.G_631_from_words words ((isPrimePow_nat_iff _).2 ⟨p,e,hp,he,rfl⟩) hm
  exact ⟨base,combined_doubling_orders base⟩

/-- The two constants in the manuscript's combined-family counting
corollary, specialized to the literal source parameter 631. -/
theorem combined_design_counts (one : ProgressionPNT 1) (three : ProgressionPNT 3)
    (sieve : LinearPairUpperSieve) {c : ℝ} (hc : 1<c) :
    BinDensity (combinedFamily 631) c (3*(c-1)/2524) ∧
    BinDensity (combinedDoublings 631) c (3*(c-1)/1262) := by
  have h := combinedFamily_asymptotic one three sieve (t:=631) (by decide) hc
  have g := combinedDoublings_asymptotic one three sieve (t:=631) (by decide) hc
  norm_num at h g
  exact ⟨h,g⟩

theorem two_source_design_orders : ∀ n ∈ twoSource 631, HadamardExists n :=
  twoSource_orders (by decide) (fun _ h => first_design_order h)

/-- The literal design of order 2524 is used once after forming the
whole list of symmetric Williamson inputs. -/
theorem structured_design_631 (c : SpenceChoice) (l : List SpenceChoice) :
    ∃ Q : WilliamsonProduct.Quad (Fin (c.width*(l.map SpenceChoice.factor).prod)),
      IsHadamard (tensorSubstitute (OrthogonalDesign.coefficients Data.t631) Q.val) ∧
      Fintype.card ((Fin 4 × ZMod 631) × Fin (c.width*(l.map SpenceChoice.factor).prod))=
        1262*(c.factor*(l.map SpenceChoice.factor).prod) :=
  structured_spence_design (t:=631) _ (OrthogonalDesign.coefficient_gram Data.t631 631 Data.t631_corr)
    (OrthogonalDesign.coefficient_cross Data.t631 631 Data.t631_corr)
    (OrthogonalDesign.coefficients_signed_partition Data.t631 Data.t631_onehot) (by simp) c l

end ButsonTowers.MultiplicativeOrders
