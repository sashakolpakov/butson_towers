# Exact per-row PSD deduplication in the independent four-row GS model

Approved mathematical scope: within one fixed field pair, one fixed literal
coarse row c_i on C6, and one fixed R/F mode, replace all candidate words
having the same entire exact nontrivial-N PSD key by one retained actual
candidate word. This preserves existence searches in the current independent
four-row bordered Goethals-Seidel model. It does not classify matrices or
preserve every potentially inequivalent matrix representative.

## Why the key is sufficient

1. The key records every coefficient of the individual Fourier norm for
   N-nontrivial characters at C6 frequencies0,1,2,3. Equality of the full
   coefficient tuples implies equality of the actual norms at every
   retained finite-field character class.
2. The fixed coarse row records the N-trivial Fourier values at all C6
   frequencies, so those omitted norms are equal as well.
3. Real rows give the remaining frequencies4 and5 by conjugation together
   with the retained N-character labels. The full individual PSD is equal
   on every character of C6 x F_p^+ x F_r^+.
4. Fourier inversion on this finite abelian group makes the entire literal
   periodic autocorrelation equal.

No assumption that the formal Gauss generators are algebraically independent
is required for the implication. Coefficient equality is already sufficient
under every evaluation. In this implementation it is also exactly faithful
to all character classes, as explained in REVIEW.md; that includes rational
F9 Gauss roots and roots proportional to the C6 generator for F3/F27.

## Why replacing one row preserves the construction constraints

The full candidate row retained by the deduplicator belongs to the same
finite pool, so it has the same sign alphabet, fixed quadratic-residue
actions, coarse row and R/F condition. Replacing a row with equal PAF
preserves the sum of the four PAFs. The commuting group-developed blocks
therefore have the same summed core Gram identity.

The finite border acts on vectors constant on N-cosets. The action of the
core on this subspace depends only on the four coarse rows. Those rows are
unchanged, so the border cross terms and any already verified flat corner
remain unchanged. Thus every successful quadruple of original words can
be replaced row by row by retained representatives with the same source
identities and border conditions. The converse holds because the retained
representatives are actual members of the original pools.

When exactly one row is free in Q and the other three are Q-reflected, the
free-row zero-w-coefficient gate also depends only on this same PSD key.
Deduplication cannot change whether that necessary condition holds.

## Required implementation and reporting conditions

* Deduplicate by equality of the entire active exact key. A short hash may
  select buckets, but equality must compare every key coordinate and keep
  all unequal collision entries.
* Keep an actual reconstructible candidate word, not merely a key or an
  arbitrary inverse-Fourier object.
* The field pair, coarse row, and R/F mode define the pool. Do not mix pools
  unless the corresponding additional constraints are explicitly carried.
* Record both raw accepted candidates and distinct PSD keys. An exhausted
  deduplicated search proves an existence exclusion in the original finite
  chart, rather than enumeration of every sign word or matrix.
* Do not transfer this argument to one-hot T rows, coupled row actions,
  Williamson amicability constraints, or any other mixed-row condition
  without retaining the additional cross-correlations/support information.
* A key match still needs literal source replay and a verified border before
  any new Hadamard order or matrix existence claim.

The proof above is a mathematical review. Source-matched collision controls
and code review belong in the variant's separate implementation receipt.
