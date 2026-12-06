import ButsonTowers.DensityNegacyclicWords
import ButsonTowers.Data.T631

namespace ButsonTowers.DensityNegacyclic

/-- The period-631 words and their full correlation and support checks are
the actual data used by the construction manuscript. -/
theorem G_631 (external : ClassicalNG) {q : ℕ}
    (primePower : IsPrimePow q) (residue : q%4=3) : HadamardExists (631*(q+1)) :=
  G_t external primePower residue Data.t631 Data.t631_corr Data.t631_onehot

/-- The published input here is a pair of sign words at each classical length. -/
theorem G_631_from_words (words : ClassicalWordNG) {q : ℕ}
    (primePower : IsPrimePow q) (residue : q%4=3) : HadamardExists (631*(q+1)) :=
  G_631 (classicalNG_of_words words) primePower residue

/-- A literal six-letter pair gives order 7572 without the classical pair theorem. -/
theorem order_7572 : HadamardExists 7572 :=
  twelve_times_t Data.t631 Data.t631_corr Data.t631_onehot

#print axioms G_631_from_words
#print axioms order_7572
#print axioms G_631

end ButsonTowers.DensityNegacyclic
