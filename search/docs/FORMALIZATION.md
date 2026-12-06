# Which manuscript results does Lean check?

All three papers use the same definition of real Hadamard existence. A witness has positive order, entries in \(\{1,-1\}\), and exact row Gram matrix \(nI\). A theorem with an explicit mathematical hypothesis proves the implication, including when that hypothesis is a published theorem. The three inventories below identify those hypotheses.

| Paper | Where to find the proof |
|---|---|
| *Butson towers and high-rank Hadamard matrices* | All 86 finite orders, all 17 selected families and the general prime-power construction. [Manuscript lists](../../formal/ButsonTowers/ManuscriptOrders.lean) · [Field construction](../../formal/ButsonTowers/FieldSpence.lean) |
| *New Hadamard orders via multiplicative functions* | The audit follows the matrix constructions, the counting function and the use of Ford’s estimates. [Theorem-by-theorem inventory](../../formal/MULTIPLICATIVE_ORDERS_VERIFICATION.md) |
| *Hadamard orders in short intervals* | The audit follows packet construction, the smooth-number input, exponent bounds and the final interval. [Theorem-by-theorem inventory](../../formal/SHORT_INTERVAL_VERIFICATION.md) |

Lean proves the exact count and gain bound for independent row choices, including a lower bound on the number of inequivalent matrices. Taking the number of adjustable entries per row to be $\lfloor n^{1/4}\rfloor$ gives $2^{(1+o(1))n^{5/4}}$ classes with condition numbers tending uniformly to one, using a published sign donor at each width. [Independent row sections](../../theory/proofs/independent_row_sections.md)

The separate [tensor-section note](../../theory/proofs/tensor_character_sections.md) has Lean proofs of its binary-field success count, the singularity obstruction in other orders, and equality of the Gram characteristic polynomials for the all-width construction.

## The construction paper

The main theorem lists 49 orders as new to the author’s knowledge. Its comparison table lists 37 with earlier constructions. Lean proves existence at each of the 86 distinct orders and for every nonnegative stage of each of the seventeen selected families. The verification script reads the numbers and family formulas from the LaTeX and compares them to the Lean declarations. [Finite orders and families](../../formal/ButsonTowers/ManuscriptOrders.lean) · [List check](../../scripts/check_lean_manuscript_inventory.py)

For a prime power $q$ congruent to one modulo four, the formal proof constructs a repeated-member starter from the quadratic character of the field of order $q$. Applying the recurrence and the T631 substitution gives order $1262(q+1)q^r$ for every $r\ge0$. The same starter works with the order-20 coefficient arrays in the paired-design proof. A skew conference core and the bordered transfer then give the fifteen listed paired orders. These arguments prove existence independently of how the printed circulants were indexed. The integer replay checks the saved representatives. A separate specialization gives order 41368, which the manuscript discusses outside its counted lists because of Pender’s earlier claim. [Uniform theorem](../../formal/ButsonTowers/UniformSpence.lean) · [Paired theorem](../../formal/ButsonTowers/PairedEndpoints.lean)

## The original construction package

The frozen verification package proves the original thirty-four finite orders and nine selected families. It retains the literal source matrices and the 143-statement audit distributed with the construction manuscript. [Frozen package](../../release/additional_source_verification/README.md)

### Statements in the frozen package

`ButsonTowers.HadamardExists n` means that a matrix indexed by `Fin n`
has entries in `{1,-1}` and satisfies `H * H.transpose = n • 1`, with
`0 < n`. The named `hadamard_<order>` theorems and the original nine all-iteration
family theorems are collected in `Endpoints.lean`, `NearWilliamsonEndpoints.lean`,
`AdditionalSpenceFamilies.lean` and `AdditionalResults.lean`.
Novelty labels belong to the dated literature ledger; the formal
statements prove existence.

The separate order-885924 comparison proves inequivalence of our sixth-root
representative to every skew Hadamard matrix of that order, including the
standard Paley matrix. Its finite-field rank proof and executable certificate
are described in the [known-order comparison](sphinx/known-orders.md).
Lean proves that the saved integer matrix is Hadamard and computes its rank in characteristic three as $1262\cdot195=246090$. It also constructs the standard Paley matrix and proves that every skew Hadamard matrix of this order has rank 442962. The executable certificate independently checks the smaller factors. [Saved matrix and exact rank](../../formal/ButsonTowers/UnrealRankExact.lean) · [Both Hadamard witnesses](../../formal/ButsonTowers/UnrealRankPaley.lean) · [Skew rank](../../formal/ButsonTowers/SkewRank.lean)

The nine families in that package are

| Character order | Hadamard order, for every `r : ℕ` |
|---|---|
| 5 | `7572 * 5^r` |
| 13 | `17668 * 13^r` |
| 17 | `22716 * 17^r` |
| Cubic recurrence | `32812 * 3^r` |
| 61 | `78244 * 61^r` |
| 101 | `128724 * 101^r` |
| 121 | `153964 * 121^r` |
| 137 | `174156 * 137^r` |
| 109, stage r+1 | `15131380 * 109^r` |

The finite data are literal Lean objects. Sound finite checkers connect
integer computations to rational periodic correlations, matrix products
and sign tests. Their successful evaluations are proved by kernel
reduction, without an external evaluator. Balanced lookup trees make the
T631 all-shift calculation practical. A source-file hash is never used as
a mathematical premise.

The [manuscript-to-Lean audit](MANUSCRIPT_LEAN_AUDIT.md) follows the
rewritten proof in order and records the exact scope and conventions.

## Proof chain

* `SixthRootPair.lean`: the rational sixth-root matrix action, its
  polynomial and adjoint identities, and multiplication/conjugation in
  scalar coordinates, from the explicit paired-matrix assumptions.
* The concrete quadratic field has a faithful action on the T631 frame.
  The proof checks its positive Hermitian form, the field dimension 1262,
  the sixth-root matrix at order 7572 and the alternate cubic representatives
  at all iterations. [Field and trace](../../formal/ButsonTowers/SixthRootField.lean) · [Representative matrices](../../formal/ButsonTowers/SixthRootRepresentatives.lean)
* `ScalarFrame.lean`: inverse-metric adjoints, weighted Gram transport,
  full framed-matrix Grams, preservation of zero, separate flatness and
  the final equality between Gram scale and expanded order.
* `GroupAlgebra.lean` and `FiniteGroupAlgebra.lean`: the faithful rational
  finite-abelian-group regular action, multiplication, inversion as
  transpose, normalized trace and the identity trace metric in the
  inverse-group basis.
* `GoethalsSeidel.lean` and `OrthogonalDesign.lean`: the actual block-array
  Gram identity, all four coefficient norms and six mixed identities,
  and the disjoint complete signed supports furnished by a T tuple.
  `ReflectionConvention.lean` identifies the reversal used in Python
  by an explicit coordinate translation for periods 127 and 631.
* `OrthogonalSubstitution.lean`: substituting an amicable sign quadruple
  gives a sign matrix with the required Gram. The scale/order equality
  remains explicit. Pairwise amicability suffices for the substituted
  matrices.
* `SpenceMatrix.lean` and `SpenceHadamard.lean`: the literal tensor
  recurrence, sign entries, symmetry, commutativity, both strong norms,
  and the growing index type and its cardinality at every iteration.
* `UnrealTripling.lean`: the cubic recurrence for the order-13 unreal
  pair, including signs, amicability and norm. Two iterations give the
  order-117 substitution used for order 295308.
* `Data/`: complete T127/T631 witnesses, all 27 original Williamson inputs,
  twelve additional compatible quadruples, eleven strong starters and their
  Paley matrices, and the order-13 unreal pair.
  For character order 121 the index group is `ZMod 11 × ZMod 11`.
* `Existence.lean`, `Construction.lean` and `Endpoints.lean`: reindexing
  the constructed matrices to `Fin n` and instantiating the concrete
  sources in the final existence and family statements.

For any incoming Hermitian matrix, the formal proof gives the coordinate
pairing after restriction of scalars, carries its Gram identity through the
restriction, and identifies iterated restriction with direct restriction in
the product basis. The concrete sixth-root example uses its verified field action and trace
form. The other existence proofs may use the explicit rational tensor
formulas directly. [Trace metrics](../../formal/ButsonTowers/TraceTowers.lean) · [Full Hermitian transfer](../../formal/ButsonTowers/HermitianRestriction.lean)

## Reproduction and trust record

The project pins Lean **4.32.0** and mathlib commit
`81a5d257c8e410db227a6665ed08f64fea08e997`, with all nine dependency
revisions locked. From the repository root:

```sh
./scripts/check_formal.sh
```

The command builds the current development, checks the printed lists and validates the audit declarations for all three papers and the tensor note. The three historical reports cover
85 original statements, ten rational sixth-root matrix identities, and
48 additional source, endpoint and family statements. The 143 selected
reports include the finite T certificates, construction theorems, every
originally announced order and all original nine families. The only permitted dependencies are
Lean's standard `propext`, `Classical.choice` and `Quot.sound` axioms.
There are no project-specific axioms, proof placeholders or native
computation certificates. Every numeric T block certificate is axiom-free;
the coverage and semantic bridges use only the standard axioms.

The [current source-only package](../../release/additional_source_verification/README.md)
contains all dependencies of the original 34-order/nine-family proof scope, the literal input bindings and all
three strict audit sets. The earlier
[source-only reproducibility package](../../release/lean_verification/README.md)
preserves the original 18-order, six-family proof snapshot, dependency lock,
85-statement audit list and checksum verifier. Its recorded replay builds a fresh extraction
using a matching pinned dependency cache. A cold download route and a
full dependency source-build route are also provided.

The [sixth-root supplement](../../release/lean_sixth_root_pair/README.md)
provides a separate source-only reproducer for those ten identities.
The original complete endpoint archive remains byte-for-byte unchanged.

## Conventions

The regular representation has entries `rho(f)[i,j] = f(j-i)`; its
involution inverts group elements. The normalized identity-coefficient
trace gives metric `I`. An unnormalized regular trace would give `|G|I`.
The group algebra may have zero divisors, and no field cancellation is
used.

For a metric identity `rho(a)^T G = G rho(star a)`, row-Gram transport
uses `G^-1`. Nondegeneracy suffices for that identity; positivity and a
flat endpoint require their own hypotheses. Weighted intermediates
need not have root entries. The final sign proof and equality with the
expanded order are separate from inherited orthogonality.

The formal scope is the mathematical construction and its concrete
witnesses. Literature priority, the correctness of search software and
the general number-field factor descriptions are independent of these existence
proofs.
