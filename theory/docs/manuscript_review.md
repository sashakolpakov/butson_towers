# Theory manuscript: proof explanation and editorial review

The submitted manuscript is *New Hadamard orders via multiplicative functions*. It has **20 pages**, with main text ending on
page 11. References begin on page 19. The abstract is about 100 words.

## Main argument

The paper asks what further Hadamard orders follow from reusing the fixed
periodic T-matrix system, and how many distinct orders its formulas supply.
The opening theorem collects both base families and the two forms of
multi-input product; the following corollary collects the interval counts.

1. The fixed system at length 631 gives a full orthogonal design of type
   `(631,631,631,631)`. Cooper–Wallis substitution turns a symmetric
   commuting Williamson-type quadruple into a sign matrix with the
   required Gram identity.
2. Turyn's strong starter satisfies two identities retained by Spence's
   recurrence. This proves `H(1262(q+1)q^r)` for every stated prime power
   and stage. The extra identities explain why an arbitrary starting
   quadruple would not suffice.
3. The periodic T-matrices also combine with a four-by-four negacyclic
   block form of the Paley matrix. This gives `H(631(q+1))` for all prime
   powers `q=3 mod4`. The proof retains the negative wrap sign and the
   transpose reflection. A cyclic subgroup of order `(q+1)/2` in the
   norm-one group has the four projective orbits used in the direct proof.
4. Classical source products preserve a reusable symmetric commuting
   quadruple. Classical products of completed Hadamard matrices instead
   minimize the final power of two under the specified rules. Applying
   the fixed design to one input keeps its multiplier once. Compared with
   ordinary `H(2524)` plus all plain inputs, this sometimes gives the same
   order and sometimes saves a factor of two. The larger factor
   `631^(k-1)` compares only against applying the design to every input.
5. Prime counting gives the first family's interval constant. A sieve
   bounds overlap with the second family, so the union has three times
   that constant. Including all doublings gives six times the original
   undoubled constant. A separate two-source argument proves growth
   faster than every fixed multiple of `N/log N`, without claiming a
   quantitative rate for that diverging factor.
6. Products with Paley orders give `H(h*product(p_i+1))` from any fixed
   seed `H(h)`. Ford's distinct-value theorem controls repeated products;
   its local theorem gives the count in each fixed-ratio interval. This
   inherits the classical de Launey–Gordon counting scale. The precise
   estimate and all analytic hypotheses are preserved in Appendix D.

The separate matrix-class consequence is in Appendix E. The two
order-885924 seed ranks, 246090 and 442962 modulo three, add under
independent Sylvester block choices. This proves at least `2^ell+1`
mutually inequivalent matrices at each order `885924*2^ell`. These are
already-known doubled orders; individual class priority is not asserted.
The classical block construction and the Cinna research note that
suggested this application remain attributed.

## Organization and language

The main text has five sections: introduction, the two uniform
constructions, reuse of the fixed design, distinct-order counts, and
further ingredients. It now presents the mathematical ideas in that
order rather than following the order in which results were added.

Appendix A contains the structured products; B proves the doubling and
two-source counts; C studies only the declared product closure; D gives
the precise Ford estimate; E gives the rank construction; and F explains
reproduction. The closure limitation is not an upper-density assertion
about all Hadamard existence orders.

The editorial pass removed research-log terms such as “retained
ingredient” and “uninflated source endpoints”, consolidated repeated
priority qualifications, and moved memory-management descriptions to the
reproduction appendix. Terminology now distinguishes the fixed design,
Williamson-type quadruples, and ordinary Hadamard inputs. Iterated
logarithms and base-two logarithms have distinct notation.

## Validation and preservation

`make paper-theory` passes with no unresolved references, duplicate labels,
or overfull/underfull boxes. `./scripts/run_tests.sh theory/tests` passes
all 69 tests. Independent reviews checked mathematical preservation and
the revised focus and language. No production code or computational
certificate was changed. The submitted ancillary bundle was freshly extracted; all four finite
commands and all 69 tests passed from that extraction.

The audited 19-page manuscript, PDF, manifests and their bound files are
preserved under `archive/theory-before-editorial-20261129/`. The original
ten-page archive and the frozen Hexagon v4 package remain unchanged.
Current hashes and pagination are in `manuscript_validation.json`.
The final audited version was submitted to Hexagon as **2611.01381v1**,
with last observed status **under_review**. The exact package and processing
receipt are under `release/hexagon_theory_20261129/`.


## Final submission pass

The final independent structure and language reviews passed. Six short
rewrites removed process narration, clarified Gram-check language, and
corrected the explanation of the divergent sum: the leading constants
are proportional to reciprocal input parameters, whose sum diverges.
The title-page draft marker was removed.

Appendix F now identifies the accompanying ancillary package, states
Python 3.11 and dependency requirements, and gives a single runner for
the four finite commands and 69 tests. All passed from a fresh extraction.
The upload contains only the manuscript and 68 Python/JSON replay files.
Four originally empty package initializers contain comments to meet
Hexagon's nonempty-file requirement; the archive was revalidated after
that packaging change. No mathematical construction or production
algorithm changed.

The requested reservation 2611.00962v2 could not be recovered. The official
API documents that canceled identifiers stay private and are never reused,
so the user's authorized submission received a new identifier.
