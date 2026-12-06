import ButsonTowers.AdditionalResults
import ButsonTowers.NearWilliamsonEndpoints
import ButsonTowers.UniformSpence
import ButsonTowers.PairedEndpoints
import ButsonTowers.KnownOrderInputs

/-! Lists from the main theorem and the comparison table. Membership certifies
existence. Literature priority and equivalence of representatives are separate. -/

namespace ButsonTowers.ManuscriptOrders

def mainOrders : List ℕ :=
  [7572, 17668, 22716, 26168, 26968, 32812, 42808, 42908,
   44728, 55288, 58052, 66328, 73196, 75128, 78244, 80728,
   82168, 86168, 91288, 91768, 93388, 98436, 108532, 118628,
   128724, 133772, 148916, 153964, 169108, 174156, 184252, 199396,
   229684, 234732, 244828, 259972, 275116, 295308, 320548, 386172,
   2985892, 4772884, 13001124, 15131380, 31305172, 38816596, 47251804, 68806764,
   291145924]

theorem mainOrders_exist (n : ℕ) (hn : n ∈ mainOrders) : HadamardExists n := by
  simp only [mainOrders, List.mem_cons, List.not_mem_nil, or_false] at hn
  rcases hn with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl
  · exact hadamard_7572
  · exact hadamard_17668
  · exact hadamard_22716
  · exact PairedEndpoints.fifteen_orders 26168 (by decide)
  · exact PairedEndpoints.fifteen_orders 26968 (by decide)
  · exact hadamard_32812
  · exact PairedEndpoints.fifteen_orders 42808 (by decide)
  · exact hadamard_42908
  · exact PairedEndpoints.fifteen_orders 44728 (by decide)
  · exact PairedEndpoints.fifteen_orders 55288 (by decide)
  · exact hadamard_58052
  · exact PairedEndpoints.fifteen_orders 66328 (by decide)
  · exact hadamard_73196
  · exact PairedEndpoints.fifteen_orders 75128 (by decide)
  · exact hadamard_78244
  · exact PairedEndpoints.fifteen_orders 80728 (by decide)
  · exact PairedEndpoints.fifteen_orders 82168 (by decide)
  · exact PairedEndpoints.fifteen_orders 86168 (by decide)
  · exact PairedEndpoints.fifteen_orders 91288 (by decide)
  · exact PairedEndpoints.fifteen_orders 91768 (by decide)
  · exact hadamard_93388
  · exact hadamard_98436
  · exact hadamard_108532
  · exact hadamard_118628
  · exact hadamard_128724
  · exact hadamard_133772
  · exact hadamard_148916
  · exact hadamard_153964
  · exact hadamard_169108
  · exact hadamard_174156
  · exact hadamard_184252
  · exact hadamard_199396
  · exact hadamard_229684
  · exact hadamard_234732
  · exact hadamard_244828
  · exact hadamard_259972
  · exact hadamard_275116
  · exact hadamard_295308
  · exact hadamard_320548
  · exact hadamard_386172
  · exact hadamard_2985892
  · exact hadamard_4772884
  · exact hadamard_13001124
  · exact hadamard_15131380
  · exact extended_spence_first_orders (n:=31305172) (by decide)
  · exact hadamard_38816596
  · exact extended_spence_first_orders (n:=47251804) (by decide)
  · exact extended_spence_first_orders (n:=68806764) (by decide)
  · exact hadamard_291145924

def comparisonOrders : List ℕ :=
  [1524, 2524, 3252, 6564, 8636, 12620, 27764, 37860,
   47956, 53004, 54968, 63100, 68148, 83292, 88340, 88568,
   91928, 103484, 113580, 123676, 138820, 143868, 159012, 164060,
   239780, 335692, 456844, 820300, 885924, 3611844, 6564924, 6817324,
   11996572, 16257084, 18629644, 23859372, 41572804]

theorem comparisonOrders_exist (n : ℕ) (hn : n ∈ comparisonOrders) : HadamardExists n := by
  simp only [comparisonOrders, List.mem_cons, List.not_mem_nil, or_false] at hn
  rcases hn with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl
  · simpa only [ZMod.card] using t127_exists _ williamson3_quad
  · simpa only [ZMod.card] using t631_exists _ williamson1_quad
  · exact KnownOrderInputs.length_three_seed (q:=541) (by norm_num) (by decide)
  · exact KnownOrderInputs.length_three_seed (q:=1093) (by norm_num) (by decide)
  · simpa only [ZMod.card] using t127_exists _ williamson17_quad
  · simpa only [ZMod.card] using t631_exists _ williamson5_quad
  · simpa only [ZMod.card] using t631_exists _ williamson11_quad
  · simpa only [ZMod.card] using t631_exists _ williamson15_quad
  · simpa only [ZMod.card] using t631_exists _ williamson19_quad
  · simpa only [ZMod.card] using t631_exists _ williamson21_quad
  · exact PairedEndpoints.fifteen_orders 54968 (by decide)
  · simpa only [ZMod.card] using t631_exists _ williamson25_quad
  · simpa only [ZMod.card] using t631_exists _ williamson27_quad
  · simpa only [ZMod.card] using t631_exists _ williamson33_quad
  · simpa only [ZMod.card] using t631_exists _ (KnownOrderInputs.known_quad (w:=35) (by decide))
  · exact PairedEndpoints.fifteen_orders 88568 (by decide)
  · exact PairedEndpoints.fifteen_orders 91928 (by decide)
  · simpa only [ZMod.card] using t631_exists _ williamson41_quad
  · exact uniform_spence (q:=89) (Nat.Prime.isPrimePow (by decide)) (by decide) 0
  · simpa only [ZMod.card] using t631_exists _ williamson49_quad
  · simpa only [ZMod.card] using t631_exists _ williamson55_quad
  · simpa only [ZMod.card] using t631_exists _ williamson57_quad
  · simpa only [ZMod.card] using t631_exists _ williamson63_quad
  · simpa only [ZMod.card] using t631_exists _ (KnownOrderInputs.known_quad (w:=65) (by decide))
  · simpa only [ZMod.card] using t631_exists _ (KnownOrderInputs.known_quad (w:=95) (by decide))
  · simpa only [ZMod.card] using t631_exists _ (KnownOrderInputs.known_quad (w:=133) (by decide))
  · exact uniform_spence (q:=361) ((isPrimePow_nat_iff _).mpr ⟨19,2,by decide,by decide,rfl⟩) (by decide) 0
  · exact extended_spence_first_orders (n:=820300) (by decide)
  · exact unreal_cubic_family 3
  · exact spence_family_53 1
  · exact spence_family_17 2
  · exact extended_spence_first_orders (n:=6817324) (by decide)
  · exact spence_family_97 1
  · exact spence_family_113 1
  · exact spence_family_121 1
  · exact spence_family_137 1
  · exact extended_spence_first_orders (n:=41572804) (by decide)

theorem inventory_size :
    mainOrders.length = 49 ∧ comparisonOrders.length = 37 ∧
    (mainOrders ++ comparisonOrders).Nodup := by decide +kernel

theorem all_finite_orders {n : ℕ} (hn : n ∈ mainOrders ++ comparisonOrders) : HadamardExists n :=
  (List.mem_append.mp hn).elim (mainOrders_exist n) (comparisonOrders_exist n)

/-- Each pair is the coefficient and multiplier printed in the main theorem. -/
def mainFamilies : List (ℕ × ℕ) :=
  [(7572,5), (17668,13), (22716,17), (32812,3), (78244,61),
   (128724,101), (153964,121), (174156,137), (15131380,109), (32812,25),
   (93388,73), (199396,157), (229684,181), (244828,193), (295308,233),
   (13001124,10301), (38816596,30757)]

theorem mainFamilies_exist (u : ℕ × ℕ) (hu : u ∈ mainFamilies) (r : ℕ) :
    HadamardExists (u.1 * u.2^r) := by
  simp only [mainFamilies, List.mem_cons, List.not_mem_nil, or_false] at hu
  rcases hu with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl
  · exact spence_family_5 r
  · exact spence_family_13 r
  · exact spence_family_17 r
  · exact unreal_cubic_family r
  · exact spence_family_61 r
  · exact spence_family_101 r
  · exact spence_family_121 r
  · exact spence_family_137 r
  · exact new_spence_family_109 r
  · exact extended_spence_families (q:=25) (by decide) r
  · exact extended_spence_families (q:=73) (by decide) r
  · exact extended_spence_families (q:=157) (by decide) r
  · exact extended_spence_families (q:=181) (by decide) r
  · exact extended_spence_families (q:=193) (by decide) r
  · exact extended_spence_families (q:=233) (by decide) r
  · exact extended_spence_families (q:=10301) (by decide) r
  · exact extended_spence_families (q:=30757) (by decide) r

end ButsonTowers.ManuscriptOrders
