# Local theory revision: mathematical review

The revised draft has **19 pages**. Main text ends on page12. AppendixA
contains the structured-source and negacyclic-block constructions;
AppendixB proves the overlap and doubling counts; AppendixC keeps the
specified product-closure limitation separate. Reproduction instructions
start on page18. The final TeX pass has no unresolved references or
overfull boxes.

The old prime-counting theorem remains the explicit baseline. The revision
adds constructive and quantitative consequences:

- Periodic T matrices give `H(t(q+1))` for every prime power `q=3 mod4`.
  The proof puts a Paley matrix into four negacyclic block rows, then uses
  the commuting signed-shift algebra and its exact transpose reflection in
  the Goethals–Seidel array. A classical negaperiodic-Golay route supplies
  the same block input. This genuinely enlarges the stated base formulas.
- The union with the original Spence family has interval count
  `3(c-1)N/(4t log N)` asymptotically. Including all doublings gives
  `3(c-1)N/(2t log N)`. A fixed finite truncation and a two-linear-form
  sieve handle overlaps; a uniform geometric tail then permits all
  doublings. No unsupported subtraction of cumulative lower bounds occurs.
- To produce smaller orders, use the fixed design on only one source and
  leave the other source endpoints uninflated. The classical optimal
  two/four/twelve-input grammar then gives
  `H(2^(2+ceil(7(k-1)/11)-k) t product((qi+1)qi^ri))`.
  This saves `t^(k-1)` compared with separately inflating every source.
  Comparing with the already available `H(4t)` plus all plain sources is
  also included; some cases agree, others improve that expression by two.
- The two-input source-first family already has an interval count growing
  faster than every fixed multiple of `N/log N`. The proof fixes a finite
  list of first primes, bounds pairwise overlaps by the sieve, and uses
  the divergence of the reciprocal constants. It claims no explicit
  growing rate from a nonuniform sieve bound.
- Mixing any fixed Hadamard seed with Paley inputs produces a shifted-prime
  product family whose distinct interval count has Ford's larger scale
  `N/log N exp((C+o(1))(log log log N)^2)`, `C=0.8178146...`.
  Ford's Theorems1,4,14 apply to the explicitly checked multiplicative
  function; the local theorem supplies the interval estimate directly.
  This inherits established Hadamard-order density machinery and is not a
  global density record. The seed can be `H(4t)`, so `2524` suffices here.
- At the separate level of matrix equivalence, the retained order885924
  representatives of ranks246090 and442962 modulo3 give at least
  `2^ell+1` inequivalent matrices of order `885924*2^ell`. The independent
  Sylvester block factorization makes ranks add. At order1771848 the three
  ranks are492180,689052,885924. These orders already follow by doubling;
  no priority claim for the individual classes is made.

Every formula is a consequence of separately established inputs. The
classical multiplication laws, Seberry–Yamada M-structures paper,
Balonin–Đoković negaperiodic Golay paper, and Ford's value-distribution
theorem are attributed in the text. The Cinna research note is credited
as the present source of the independent-block suggestion; it is not
credited with inventing the classical matrix formula.

Independent review passed in two parts. `theory_construction_audit`
checked the structured-source product, optimal mixed-input comparison,
projective-line Paley action and full negacyclic reflection proof.
`density_results_audit` checked the source/union/doubling counts, pure
product improvement, Ford local-theorem application, grammar scope, and
matrix rank bootstrap. Final source/PDF hashes are in `validation.json`.
The canonical new code commands are included in the reproduction appendix;
the parent agent validates their implementation and finite scopes.

The reviewed revision is installed locally in `theory/manuscript/`. Its new
production modules and finite controls are in `theory/code/` and `theory/tests/`.
Nothing has been uploaded or submitted; publication requires Sasha’s approval.
