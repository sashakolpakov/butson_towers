import ButsonTowers.ShortIntervalCliffordData
import Mathlib.LinearAlgebra.Matrix.Notation

/-! The three fixed character matrices in the packet manuscript. Row masks
encode exactly its quadratic sign table with the first coordinate in bit 0.
Their entries, squares and commutation relations are checked over the rationals. -/
namespace ButsonTowers.ShortIntervalClifford
set_option maxRecDepth 20000
set_option maxHeartbeats 0

private def maskMatrix (rows : Fin 16 → ℕ) : Matrix (Fin 16) (Fin 16) ℚ :=
  fun i j => if (rows i).testBit j.val then -1 else 1

def E : Matrix (Fin 16) (Fin 16) ℚ :=
  maskMatrix ![0,43690,52428,26214,61680,23130,15420,38550,65280,21930,13260,39270,4080,42330,49980,27030]

def F : Matrix (Fin 16) (Fin 16) ℚ :=
  maskMatrix ![30788,30644,17543,46216,7714,4562,8929,53998,57634,61138,8734,53777,30907,30539,48007,19336]

def G : Matrix (Fin 16) (Fin 16) ℚ :=
  maskMatrix ![5160,45426,55060,36273,33470,55323,16770,58584,36174,10260,45453,60200,58407,48770,55524,32190]

theorem signE : IsSignMatrix E := by
  intro i j
  unfold E maskMatrix
  split <;> simp

theorem symE : E.transpose=E := by
  ext i j; exact (by decide +kernel : ∀ i j, E.transpose i j=E i j) i j

theorem sqE : E*E=(16:ℚ) • 1 := by
  ext i j; exact (by decide +kernel : ∀ i j : Fin 16, (E*E) i j=((16:ℚ) • (1 : Matrix (Fin 16) (Fin 16) ℚ)) i j) i j

theorem signF : IsSignMatrix F := by
  intro i j
  unfold F maskMatrix
  split <;> simp

theorem symF : F.transpose=F := by
  ext i j; exact (by decide +kernel : ∀ i j, F.transpose i j=F i j) i j

theorem sqF : F*F=(16:ℚ) • 1 := by
  ext i j; exact (by decide +kernel : ∀ i j : Fin 16, (F*F) i j=((16:ℚ) • (1 : Matrix (Fin 16) (Fin 16) ℚ)) i j) i j

theorem signG : IsSignMatrix G := by
  intro i j
  unfold G maskMatrix
  split <;> simp

theorem symG : G.transpose=G := by
  ext i j; exact (by decide +kernel : ∀ i j, G.transpose i j=G i j) i j

theorem sqG : G*G=(16:ℚ) • 1 := by
  ext i j; exact (by decide +kernel : ∀ i j : Fin 16, (G*G) i j=((16:ℚ) • (1 : Matrix (Fin 16) (Fin 16) ℚ)) i j) i j

theorem mulEF : E*F=(F*E) := by
  ext i j; exact (by decide +kernel : ∀ i j, (E*F) i j=((F*E)) i j) i j

theorem mulEG : E*G=(G*E) := by
  ext i j; exact (by decide +kernel : ∀ i j, (E*G) i j=((G*E)) i j) i j

theorem mulFG : F*G=-(G*F) := by
  ext i j; exact (by decide +kernel : ∀ i j, (F*G) i j=(-(G*F)) i j) i j

end ButsonTowers.ShortIntervalClifford
