(results)=
# Completed results and construction targets

The published construction paper gives **49 real Hadamard orders new to the
best of the author's knowledge**, **37 recovered known orders** and
**seventeen selected infinite families**. The finite inventory counts
**86 distinct orders**. The periodic T127 ingredient is a separate result.
Version 4 incorporates the paired-design constructions and the extended
Spence families. The 25 November package covered 18 new orders, and
version 3 covered 34 new orders and nine families.
[Hexagon work record](https://hexagonmath.org/api/v1/works/2611.01070) ·
{repo-file}`Version 4 manuscript and verification <release/hexagon_2611_01070_v4/README.md>`

The fifteen later paired-design orders, eight added Spence families and six
newly audited first expansions have mathematical proofs and independent exact
executable replay. The Lean scope remains the original 34 finite orders and
original nine families. The seventeen selected families comprise sixteen
Spence specializations and the cubic family; nineteen fixed-q Spence
recurrences are verified. The uniform theorem gives `H(1262(q+1)q^r)` for
prime powers `q=1 mod4` and integers `r>=0` and is not counted again.

All 37 positive prior constructions and the order-885924 matrix comparison
are given separately in {ref}`known-orders`.

The complete finite list is in the manuscript's main theorem and the
{repo-file}`source inventory <search/docs/SOURCE_INVENTORY.md>`.

The source recipes and individual status evidence are retained in the
{repo-file}`dated construction ledger <search/docs/HADAMARD_HIGHER_ORDER_RECORDS.md>`
and its {repo-file}`machine-readable union <certificates/scalar-lift/completed-order-inventory-v3.json>`.
A repeated construction of the same order contributes once to these counts.

## Which objects are new

The new finite T631 input supplies the reusable disjoint design. The small
Butson and Williamson inputs and the classical source recurrences retain
their original attribution. The output orders and the finite T127 ingredient
have their own novelty claims. In particular, a classical source family and
a new output family are different statements; see {ref}`families`.

The T127 input gives a real order-1524 matrix by width-three substitution,
but that real order is known. Its separate T-matrix result is not counted as
a new real Hadamard order. The project does not classify all matrices at any
of the high orders, nor claim inequivalence from a changed search seed.

The group-algebra restrictions can use known sources even when their complex
field components are nonflat. What matters is their exact norm together with
the actual reconstructed sign blocks; see {ref}`construction-group-algebra`.

## Conditional endpoint recipes

The dated selection pairs symmetric Williamson sources with eight unresolved
orders below 10000, using seven prime input lengths. The
{repo-file}`selection and proof <search/docs/WILLIAMSON_SYMMETRY_SEARCH.md>`
describe the admissible multipliers, forced signs and independent solvers.
All ten recent runs are paused for strategy review with complete retry states
preserved and no verified new source. The unstarted 3004 and 5692 choices
are no longer queued. The eleven earlier one-hot T-input workers also remain
paused. No result from this selection has been added to the completed
inventory above. The later complete empty W919/m54 C3 computation
excludes that specified chart only; its weaker charts remain open. The
{repo-file}`next strategy <search/docs/SYMMETRY_FIRST_ECHELONS.md>` prioritizes reuse
and symmetry in three tiers through order 100000. The separate
{repo-file}`continuing T-source campaign <search/docs/CONTINUING_SOURCE_CAMPAIGN.md>`
and {ref}`conditional one-head coverage <source-coverage>` retain their own
frozen inputs, bounded results and verification queues. Their search counts
do not automatically update the completed inventory.

A completed periodic T-input of length $p$ combines with a verified source
width $w$ to give order $4pw$. Each additional result requires its finite
witness, exact endpoint verification and dated literature check.
{ref}`campaigns` records the retained search interfaces and their exact
verification stages.

The {repo-file}`construction scope <search/docs/RESULTS_SCOPE.md>` defines the
project boundary. Finite phase/torsion classifications in the earlier
`complex-hadamard` repository have separate objects and claims.
