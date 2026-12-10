# Hadamard existence, coverage and matrix production

*Butson Hadamard matrices of order 8q from finite fields* constructs a Butson matrix of order \(8q\) over \(p\)th roots of unity for every odd field of size \(q=p^e\ge7\). Its entries come from applying an additive character to a generalized Hadamard array. At order 56 a table on the affine group gives two monomially inequivalent seven-phase matrices. [Paper](../manuscripts/butson_hadamard_matrices_of_order_8q_from_finite_fields.pdf) · [Exact replay](../scripts/replay_index_eight.py)

*New Hadamard orders via multiplicative functions* counts orders obtained
from fixed designs and their products. It has 20 pages, with the main
text through page 11. [PDF](../manuscripts/new_hadamard_orders_via_multiplicative_functions.pdf) ·
[LaTeX source](../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) ·
[Proof explanation and audit](docs/manuscript_review.md)

*Hadamard orders in short intervals* bounds the distance to the next
Hadamard order. [PDF](../manuscripts/hadamard_orders_in_short_intervals.pdf) ·
[LaTeX source](../manuscripts/hadamard_orders_in_short_intervals.tex)

*Hadamard sections of Paley matrices* determines exactly which odd finite fields contain a section of order twelve. For \(q=p^e\ge47\), except \(q=49\), the section gives a Butson matrix of order \(12q\) over \(p\)th roots of unity. The smallest odd field admitting an order-sixteen section has 127 elements. For independent random sign rows the median height lies in [587, 628] on twelve fixed columns and in [4,682, 4,841] on sixteen. [PDF](../manuscripts/hadamard_sections_of_paley_matrices.pdf) · [Repository replay](../scripts/replay_paley_sections.py)

Giving each row its own control produces \(2^{(1+o(1))n^{5/4}}\) inequivalent square sign matrices at every sufficiently large width. Every section has condition number tending to one. The finite proof uses only a bound on how many adjustable entries meet each row and column. [Independent row sections](proofs/independent_row_sections.md)

[Choosing a tensor section](proofs/tensor_character_sections.md) gives an exact probability for sign matrices at binary field widths and an elementary approximation in every dimension. The note specifies which parts Lean checks.

In every dimension \(n\), one can encode and recover signals with exactly
Hadamard gain using a real square matrix whose coefficients differ in
magnitude from one by at most \(n^{-1/2+o(1)}\). For square binary
measurements in white noise, a separate construction brings the average
variance within a factor \(1+n^{-1+o(1)}\) of the ideal. Its exponent
is optimal over odd widths. In white Gaussian noise the same square
binary design, with freshly randomized input signs and labels, also
matches the ideal risk asymptotically for every bounded-loss decision
on the full decoded signal. [Joint Gaussian comparison](proofs/square_sign_gaussian_law.md) ·
[A noise level shared by all channels in a scan](proofs/square_sign_gaussian_law.md#when-the-noise-level-varies-between-scans) ·
[Every-order signal transforms](proofs/near_binary_signal_transforms.md)
· [Quantization at the original width and bit budget](proofs/near_binary_signal_transforms.md#quantizing-a-signal-at-its-original-width)
· [One fixed binary transform for a prescribed bank of filters](proofs/square_sign_gaussian_law.md#a-fixed-binary-transform-for-prescribed-outputs)
· [Fixed finite-level transform with fast decoding](proofs/near_binary_signal_transforms.md#how-many-calibrated-coefficient-levels-suffice)
· [Power penalty for a fixed binary transform](proofs/near_binary_signal_transforms.md#how-much-signal-to-noise-ratio-does-a-fixed-binary-design-cost)
· [Guaranteed noise tolerance for a fixed binary transform](proofs/near_binary_signal_transforms.md#how-much-bounded-noise-can-a-fixed-binary-transform-tolerate)
· [Finite worst-case decision loss at equal noise](proofs/near_binary_signal_transforms.md#what-is-the-largest-loss-for-a-decision-at-the-same-noise-level)
· [Effect of donor distance on binary conditioning](proofs/near_binary_signal_transforms.md#how-the-donor-distance-controls-binary-rounding)
· [Stable processing with a fixed binary transform](proofs/short_border_signal_variance.md#stable-signal-processing-with-one-fixed-binary-transform)
· [Binary variance bound](proofs/short_border_signal_variance.md) ·
[Full-scan imaging example](proofs/full_scan_imaging.md)

The [manuscript index](../manuscripts/README.md) gives the build and
reproduction instructions for each paper. The theory [code](code/) and
[tests](tests/) are in this directory.

For the proofs about Paley matrices used in the random pair tests, see
the [support estimates and integer minors](proofs/paley_sampler_inputs.md)
and the [restricted pair test](proofs/parity_pair_window.md).

The fixed T631 source has several consequences:

- Turyn–Spence sources give `H(1262(q+1)q^r)` for every prime power
  `q=1 mod4` and every `r>=0`.
- Negacyclic Paley blocks give `H(631(q+1))` for every prime power
  `q=3 mod4`. The union contains 88,828 distinct orders through one billion.
  These are counts of formula outputs; finite-order priority remains in
  the [constructive ledger](../search/docs/RESULTS_SCOPE.md).
- Mixed products use the factor 631 once. For k sources, the optimal
  stated product rules give order
  `2^(2+ceil(7(k-1)/11)-k) * 631 * product((q_i+1)*q_i^r_i)`.
  A separate source product preserves a Williamson-type quadruple for reuse.
- Products with classical Paley inputs inherit Ford's larger distinct-order
  counting scale in every fixed-ratio interval. This is a classical
  consequence, rather than a new global density record.
- Independent block choices turn our rank-distinguished order-885924 pair
  into at least `2^ell+1` inequivalent matrices at order `885924*2^ell`.
  These orders already follow by doubling. The matrix-class assertion and
  the order counts have separate scopes.

Run from the repository root:

```sh
make test-theory
make paper-theory
make paper-theory-intervals
python -m theory.code.structured_sources --output /tmp/structured-sources.json
python -m theory.code.paley_t_product --prime 43 \
  --order-count-limit 1000000000 --output /tmp/paley-t-product.json
python -m theory.code.block_bootstrap --output /tmp/block-bootstrap.json
```

`paley_t_product` verifies the literal T631 data and small negacyclic
blocks, then accesses the order-27764 matrix by an implicit entry recipe.
Its numerical implementation covers bounded prime fields; the paper proves
existence for all stated prime powers. Dense controls have an explicit size
budget. `block_bootstrap` checks full small matrices and direct modular
ranks, and binds the existing large-seed rank certificate without allocating
an order-885924 matrix. See its [production guide](docs/BLOCK_BOOTSTRAP.md).

The [density and bootstrap audit](docs/DENSITY_BOOTSTRAP_AUDIT_20261129.md)
links the primary literature and Cinna's research note. The original
[finite counting replay](proofs/interval_counting_replay.md),
[product/quaternion assessment](proofs/quaternion_composition.md), and dated
certificates retain their declared scopes. The first ten-page local theory
draft is preserved under `archive/theory-local-v1-20261129/`.
The audited 19-page draft and its verification files are preserved under
`archive/theory-before-editorial-20261129/`.

The theory manuscript was published on 29 November 2026 as
**2611.01381v1**. [Hexagon work record](https://hexagonmath.org/api/v1/works/2611.01381)

The [frozen submission and ancillary replays](../release/hexagon_theory_20261129/README.md)
record the exact deposited files and processing receipt. The theory paper
adds no Lean theorem to the existing formalization.

The submitted source package contains a self-contained `anc/replay/` bundle.
After extraction, run `python run_replays.py --tests` from that directory;
its README records Python and dependency requirements. All four controls
and all 69 tests passed from a fresh extraction.

## Research beyond the submitted paper

For every positive odd integer \(q\), an ordinary real Hadamard matrix
of order \(2^e q\) exists for every integer \(e\ge C\,3^{\log^* q}\).
Here \(\log^*\) counts the base-two logarithms needed to reach two.
Consequently every sufficiently large \(x\) has a Hadamard order
strictly above it within \(2^{C'3^{\log^*x}}\). This upper bound grows
more slowly than every fixed iterate of the logarithm. Drappeau and
Shao express every sufficiently large target as a sum of three integers
with small prime factors. Multiplying matrix packets for those factors
introduces extra powers of two in the length. We match the low binary
digits of the desired length to absorb those powers of two and reach
the length exactly. The paper also gives symmetric matrices
at every integer exponent \(e\ge 2^{C''3^{\log^*q}}\).
Existence at \(4q\) for all sufficiently large odd \(q\) remains open.
[*Hadamard orders in short intervals*](../manuscripts/hadamard_orders_in_short_intervals.pdf) ·
[Hexagon submission 2612.00445v1](../release/hexagon_short_intervals_20261204/README.md) ·
[Proof](proofs/friable_packet_orders.md) ·
[Finite replay](code/doubling_block_packets.py) ·
[Separate note on orders outside the earlier product construction](proofs/interval_coverage.md#a-power-saving-for-the-completed-matrix-products)

At a prescribed odd index \(m>1\), a tower of complete entrywise
Butson morphisms from a smaller nontrivial source can reach order
\(4m\) precisely when a quaternary Hadamard matrix of order \(2m\)
exists. For every sufficiently large odd \(m\) we can construct
\(m-O(m^{21/40})\) mutually orthogonal rows of that exact width.
A construction with a real second panel is uncompletable for almost
every odd \(m\) when its two panel sizes differ by \(o(\sqrt m)\).
A different choice builds four phases into the second panel. For
every two rows, their entrywise ratios then have an imaginary value
in \(m/2+o(m)\) positions. No pair can acquire the single imaginary
entries used in the conference argument by changing row and column
phases. Their imaginary supports can be extended to meet all the
row-pair parity conditions. The integer equations
for extending them to \(2m\) orthogonal rows remain open.
[Quaternary sources and the prescribed-width construction](proofs/quaternary_sources_at_odd_indices.md) ·
[Sign choices and completion equations](proofs/quaternary_sign_lifts.md) ·
[Gap in the number of imaginary entries](proofs/imaginary_entries_in_quaternary_sources.md).

Higher-dimensional sign tensors can have orthogonal hyperplanes in
every direction and real rank at most two on every coordinate plane,
at every even side length greater than two. Choosing the hidden
indices separately for each row leads to an exact resampling criterion.
For the quaternary prefix above, uniformly sampling the remaining
signs subject to their parities succeeds with probability at most
\(\exp(-cN^{21/20})\) at width \(N=2m\) for the stated prime interval.
[Sections of sign tensors](proofs/sections_of_sign_tensors.md) ·
[Probability bound for the prescribed rows](proofs/quaternary_sign_lifts.md#sampling-all-the-free-signs)

A paired scalar-group construction gives \(N-N/(\log H)^A\) orthogonal
fourth-root rows for all but \(O_{A,E}(H/(\log H)^E)\) even widths
in every sufficiently long interval of length \(H\). The remaining
rows still have to satisfy the integer Gram equations. In a different
construction, individually selectable rows can be appended to a
conference frame at every sufficiently large odd index. On a positive
proportion of indices the two panel sizes can differ by as little as
\(O_\gamma(N^{1/2+\gamma})\) for any fixed \(0<\gamma\le 1/10\).
[Near-full frames](proofs/quaternary_scalar_group_frames.md) ·
[Every-width extensions](proofs/real_tail_conference_extensions.md) ·
[Smaller panel gap](proofs/narrow_quaternary_frame_extensions.md)

The grouped frame can retain two quaternion symmetries on every set of
four real rows. A separate choice of the group assignments gives an
additional quaternary row while preserving every row of the lifted
donor. At almost every odd index the two quaternion symmetries also
give two families of further quaternary rows on one fixed frame.
Every choice from one family is perpendicular to every choice from
the other. Once three quaternary rows are missing at width \(2m\) for odd
\(m\ge3\), the completion is unique up to phases and row order.
[Quaternion frames in intervals](proofs/quaternion_scalar_group_frames.md) ·
[Extending a grouped frame](proofs/quaternary_scalar_group_extra_row.md) ·
[Two further complex rows in one frame](proofs/quaternion_scalar_group_extra_row.md) ·
[Unique terminal rows](proofs/quaternary_terminal_row_pools.md)

With five rows missing, two distinct eligible lines suffice to certify
completion, even if they conflict with each other. Reserving a pool
of alternatives gives a shorter resampling test. A separate algorithm
finds the largest orthogonal set drawn from two prescribed frames by
bipartite matching.
[Completion with a reserved pool](proofs/quaternary_terminal_row_pools.md#leaving-one-pool-out-of-the-resampling) ·
[Mixing two frames](proofs/quaternary_terminal_row_pools.md#mixing-rows-from-two-orthogonal-frames)

Any prescribed triple of orthogonal fourth-root rows extends to a
fourth row at its original width. At every sufficiently large even width
\(N\), we can keep those three rows and add at least
\(2N/7-O_\epsilon(N^{11/20+\epsilon})\) more for every fixed
\(\epsilon>0\). Each new position has sixteen choices up to
phase, and every combination gives mutually perpendicular rows.
The proof starts by dividing the three given rows into pieces of
widths four, six and eight. A second family of columns lets each new
row change phase on part of its length.
A separate construction describes near-half frames using just ten
fixed banks of four-column words.
[Every prescribed triple extends](proofs/quaternary_matching_row_extensions.md#every-prescribed-triple-extends) ·
[Constructing the independent positions from three rows](proofs/quarter_width_from_a_quaternary_triple.md) ·
[Local four-column banks](proofs/quaternary_rows_from_local_banks.md)

When the initial rows can be chosen, every sufficiently large width
\(N=2m\) with odd \(m\) admits \(N/3-O(N^{21/40})\) mutually
perpendicular positions with sixteen independent choices per position.
The coefficient \(1/3\) is sharp for zero conflicts. The same construction
gives full sign squares with at most two row conflicts per row at every
sufficiently large multiple of four.
[Independent choices and the remaining column conflicts](proofs/independent_quaternary_panel_phases.md)

### Where the row-selection argument stops

The goal was to reach \(2m-3\) perpendicular fourth-root rows at every
sufficiently large odd \(m\). The final three rows would then give a
square and hence a real Hadamard matrix of order \(4m\). The resampling
theorem works once each candidate family has at most \(1/4\) expected
conflicts with all the others combined. Constructing enough such
families remains open. [Resampling theorem](proofs/sections_of_sign_tensors.md#when-a-row-dependent-section-works) ·
[Final three rows](proofs/quaternary_adjacent_column_completion.md)

In the real mixed conference construction the beginning of each missing
row comes from a known list of \(2h\) sign patterns, each required
once. They occur in pairs with a prescribed sum. Its exact real
\(\ell^1\) norm rules out a square for both of the proposed donor
alignments at all sufficiently large widths. They do supply
\(c\log m\) additional positions with independent choices on a
frame below half-height. Further resampling of either alignment
cannot give the required square. The pair test and the exhaustive
decoder remain available for other donors. [Partner-sum obstruction](proofs/paired_rows_in_mixed_conference_frames.md#a-conference-column-cannot-supply-the-upper-signs-of-a-head) ·
[Partial families and their exclusion](proofs/anchored_rows_in_mixed_conference_frames.md#why-neither-anchored-donor-can-complete) ·
[Exact row search](proofs/decoding_mixed_conference_rows.md) ·
[Matching a perpendicular pair](proofs/matching_opposed_rows_by_scores.md)

Allowing complex phases in the second half of the donor changes the
problem. A full square then needs equal numbers of two kinds of rows,
distinguished by the parity of their imaginary entries in that half.
The phase test is necessary. At width 14 some nonconstant phase choices
give a verified square. At general widths the partial construction
supplies rows of the first kind and gives no supply of compatible
rows of the second kind. That is the unresolved step at which this
investigation was paused. No new full Hadamard order resulted from
this line. [Phase test and exact finite control](proofs/two_head_types_in_phase_modified_frames.md)

### Extending a square by four

Another construction increases the width by four. In a successful
step the unused rows of four local square donors supply all columns
on one side. On the other side, entries for just two groups, totaling
\(N/2+1\) rows, can determine the entire square. The recovered entries
must pass a Gaussian-integer congruence. A continuation to the next
width also requires local completions of the new groups. Two consecutive
steps have been checked at widths six, ten and fourteen. Allowing arbitrary
column permutations and phases in each new donor gives at most four times
the square of its width in candidate column lines. Three missing columns
suffice for a square, and one missing column suffices to retain all four
donors when the selected lines respect their multiplicities.
The exact weight equations also certify a reusable step from a feasible
solution on at most two more lines than missing columns. At every
sufficiently large donor width, three extra lines still suffice for a
reusable step and four suffice for a square with the given prefix.
A separate test on the graph of nonorthogonal lines rules out columns
that cannot have fractional weight. If the positive
lines split into orthogonal pieces of dimension at most three, every
feasible solution is integral at \(3\nmid m\). A rank test over
\(\mathbb F_9\) and a test on triples of candidate columns apply at the
remaining odd indices.
[Bounds with a few extra columns](proofs/few_extra_donor_columns.md) ·
[Solving a sparse catalogue](proofs/quaternary_sparse_catalogue.md) ·
[Proof of the component tests](proofs/quaternary_small_components.md#rounding-all-the-components-of-a-prescribed-complement) ·
[Generating and resampling the column families](proofs/quaternary_donor_column_pools.md) ·
[Recovering donor row assignments from anchors](proofs/quaternary_donor_anchors.md) ·
[Choosing the unused donor rows for the next width](proofs/quaternary_donor_lookahead.md) ·
[Local completions with repeated donor columns](proofs/quaternary_donor_column_types.md) ·
[Four-bank transfer](proofs/quaternary_donor_banks_on_one_panel.md#an-exact-four-column-increase-from-completed-local-banks) ·
[Half-panel calculation](proofs/gluing_quaternary_panels.md#leaving-two-of-the-four-groups-blank) ·
[Testing candidate banks in pairs](proofs/quaternary_donor_banks_on_one_panel.md#testing-candidate-banks-in-pairs)

At the other end of the construction, a quarter-conflict certificate
for uniform projective pools with \(d\) rows missing can have at most
\(47d\) positions with more than one choice. Positions with a line
of mass at least one half can be settled together while preserving
a continuation, using an explicit rule for ties. At \(d=3\) at most
45 uniform positions still need a search.
[Dimension bound and deterministic selection](proofs/sections_of_sign_tensors.md#which-choices-must-be-settled-near-the-last-three-rows)

At complex width \(N=2m\), \(m\) odd, a shared pool of group labels
gives \(k\asymp\epsilon^2N\) independent row samples above a fixed
frame. Each pair conflicts with probability exactly \(1/(5k)\).
Redrawing the two conflicting rows costs fewer than \(k/6\) pair
redraws on average. The fixed height is at least \((1/2-\epsilon)N\)
at every sufficiently large width, and \((1-\epsilon)N\) outside a
sparse exceptional set in every long interval. A separate construction
preserves independent choices of additional blocks introduced at
successive scales. [Shared-label row families](proofs/quaternary_rows_with_shared_group_choices.md) ·
[Independent choices across scales](proofs/independent_quaternion_extensions_across_scales.md) ·
[Simultaneous donor rows and the remaining bulk condition](proofs/quaternion_simultaneous_donor_rows.md)

The choice of physical groups can decide whether a given prefix has
any continuation at all. An even set of perpendicular sign rows
with constant coordinatewise product at real width \(4\bmod8\)
prevents every further sign row. The grouped model also gives exact
linear constraints for rows that vary within a group, and explicit
examples realize all physical contrast ranks in the stated regimes.
[Maximal placements and the tail test](proofs/group_scores_mod_eight.md) ·
[Physical contrast equations](proofs/quaternary_group_contrasts.md) ·
[Sign patterns realizing the joint moment](proofs/quaternary_group_contrasts.md#sign-patterns-realizing-the-physical-moment) ·
[Compatible tail and contrast columns at density-one widths](proofs/quaternary_scalar_group_frames.md#choosing-the-tail-and-a-frame-for-the-missing-contrasts) ·
[Choices of varying physical entries](proofs/quaternary_group_contrast_choices.md)

At every sufficiently large odd index a maximal frame can be built with
a genuine exchange. Any designated group of rows can be moved to give
one more row while retaining every other group. For a fixed accuracy
the group size is bounded independently of the width. The initial
height can be near half at every width and near full at almost every
width in each long interval. The gains can also be amplified through
successive widths. A separate construction permits many successive
single-row exchanges at every sufficiently large odd index.
[Moving one group](proofs/moving_one_group_of_hadamard_rows.md) ·
[Two independent new rows](proofs/quaternion_scalar_group_extra_row.md#two-independent-repairs-after-releasing-two-packets) ·
[Several single-row exchanges](proofs/repairing_one_row_of_a_maximal_frame.md) ·
[Descendants of an extra quaternion row](proofs/linear_descendants_of_an_extra_quaternion_row.md)

When the complement has small dimension, pairs of columns of the
residual Gram matrix can give explicit missing rows. A direct argument
completes any fourth-root prefix at even width with at most three rows
missing. One can also recognize a class of five-row completions from the
magnitudes of its residual entries.
[Forced rows and the three-row proof](proofs/quaternary_adjacent_column_completion.md) ·
[Recognition from column directions](proofs/quaternary_simplex_completion.md) ·
[Integral score equations and row recovery](proofs/quaternary_projected_lattice_deletions.md)

For uniform random row and column labels in a finite abelian character
table, the probability of reaching \(N-3\) quaternary rows is at most
the independent-entry probability under the specified prefix. A
separate generator lists every actual next row on a specified admissible
mask and computes the exact independent pair-conflict probabilities.
[Character sections](proofs/quaternary_character_sections.md#the-chance-that-a-random-character-section-completes-prescribed-rows) ·
[Row pools](code/quaternary_row_pools.py)

At width \(N=2m\), \(m\) sufficiently large and odd, each of
\(\asymp N/a\) positions can accept an arbitrary prescribed fourth-root
head of length \(a\), provided a quaternary Hadamard matrix of order \(a\)
is supplied and \(a\le N/64\). Choose distinct positions and all the
resulting rows are orthogonal. Choose positions independently and uniformly
and two rows conflict exactly when their positions coincide. For fixed \(a\)
this gives pair failure of order \(1/N\). A rank bound shows why a whole
Walsh block must be broken on the way to \(N-3\) rows.
[The construction, probability and rank bound](proofs/walsh_blocks_for_prescribed_heads.md) ·
[Exact replay](tests/test_walsh_block_sections.py) ·
[Why a single sampling law cannot meet the resampling threshold](proofs/sections_of_sign_tensors.md#drawing-every-row-from-the-same-distribution)

The same count \(\asymp N/a\) of independent positions is possible
for sign heads when each fixed row must have just one imaginary entry.
It holds at every sufficiently large \(N\equiv2\bmod4\), for a supplied
symmetric conference head of size \(6\le a\le N/1024\) with
\(a\equiv N\bmod8\). Sizes six and ten together cover every such
width. At \(a\asymp\log N\) it gives \(\asymp N/\log N\) positions.
[Active diagonal changes and exact replay](proofs/active_markers_for_sign_heads.md)

In the nearly half-height conference construction with
\(b-a=O(N^{21/40})\), choosing donor rows uniformly and signing them
independently relative to the conference panel admits even one
additional quaternary row with probability at most
\(\exp(-\Omega(N^{17/40}))\). This bound holds at every sufficiently
large prescribed width, including known Hadamard orders. Two integer
tests can certify that a particular choice has no extra row.
[Coherence and pivot tests](proofs/quaternary_sources_at_odd_indices.md#what-happens-when-the-real-donor-rows-are-chosen-uniformly) ·
[Bound for random relative signs](proofs/quaternary_sources_at_odd_indices.md#random-relative-signs-at-every-prescribed-width) ·
[Exact recovery by linear programming](proofs/quaternary_tail_lp.md)

Given proposed rows, their inner products with the two panels determine
exactly which signed donor assignments work. Grouping equal score
vectors gives both a witness and the exact assignment count. In the
opposite direction, a bound on the donor's column inner products lets
two rounds of integer arithmetic recover or exclude the tail of a
prescribed head. For real frames satisfying both the singleton and
rounding bounds, checking the donor columns as heads exhausts every
possible next row up to phase.
[Choosing compatible assignments](proofs/quaternary_tail_lp.md#choosing-the-native-signs-and-row-pairing-for-proposed-rows) ·
[Two-round recovery](proofs/quaternary_tail_lp.md#two-nearest-root-rounds-can-replace-the-linear-program)

In a separate construction starting with nearly \(N/2\) fixed rows,
one common column marker and repairs on whole tensor fibers give
\(\gg N^{1/5}\) additional positions with specified heads. Every choice
of one row at each of these positions extends the frame. The resulting
height remains below \(N/2\).
[Prescribing sign heads](proofs/quaternary_tails_for_prescribed_sign_heads.md#keeping-the-conference-panel-and-a-real-tail) ·
[Coordinating tails for a prescribed list](proofs/quaternary_tails_for_prescribed_sign_heads.md#equal-weights-give-a-square-root-number-of-prescribed-heads) ·
[How much a late repair has to change](proofs/sections_of_sign_tensors.md#how-many-entries-a-late-repair-must-touch) ·
[Extending the near-half frame](proofs/quaternary_fiber_replacements.md) ·
[A restriction on reciprocal heads](proofs/reciprocal_heads_of_tensor_frames.md) ·
[Recovering a tail with repeated column blocks](proofs/recovering_quaternary_tail_blocks.md)

At height \(N-3\), fixing the imaginary masks and the sign parities
against the retained masks leaves exactly four sign changes per
nonfirst row. The four sets of columns on which they act all have odd
size. Their Gram sums give an exact selector with a binary linear
step and branching only on the remaining forbidden differences.
The rank of the masks over the binary field also gives lower bounds
on the size of a character table containing such a frame.
[Four choices at three missing rows](proofs/quaternary_sign_lifts.md#deciding-a-sign-section-at-three-missing-rows) ·
[Character and Walsh donors](proofs/quaternary_character_sections.md)

At every sufficiently large odd \(m\), an appropriate choice of the two
panels at width \(N=2m\) supplies \(c\log N\) additional row positions.
Each new row may choose its own set of columns to change, and every
combination preserves orthogonality. With a symmetric arrangement
the corresponding columns also have fourth-root entries and the
required Gram. The remaining square block has a complex Gram completion.
Requiring its entries to be fourth roots is still open. The enlarged
frame has fewer than half the rows of a square. At the other end of the construction,
\(N-4\) exact rows suffice if their dephased imaginary masks extend to
an admissible square support.
[Row families and exact replay](proofs/quaternary_tensor_row_families.md) ·
[A construction with only dyadic tail factors in its order modulus](proofs/quaternary_quarter_turn_extensions.md) ·
[Coordinating two choices per row](proofs/sections_of_sign_tensors.md#when-two-choices-per-row-are-enough) ·
[Four-row completion test](proofs/quaternary_sign_lifts.md#four-missing-rows-and-the-choice-of-signs)

A separate coding argument gives \(4n/3-O(n^{21/40})\) sign words
at every sufficiently large admissible width \(n\), with pairwise
Hamming distances at least \(n/2\). The two-panel construction
has a sharp ceiling of \(4n/3\). A code of size \(2n-8\) at that
distance would suffice for a full matrix.
[Binary codes at a prescribed width](proofs/binary_codes_at_prescribed_width.md)

For every odd input \(q\), a randomized algorithm finds an exact recipe
at the same exponent bound in expected
\(\exp(O(\sqrt{\log q\,\log\log q}))\) bit operations. Both storage and
the work needed to read one matrix entry are polynomial in the bit length
of \(q\). The planner accepts an odd part or an interval endpoint and
can save the resulting matrix recipe for independent replay.
[Algorithm, proof and commands](proofs/constructing_short_interval_orders.md)

There is a separate consequence at orders with just two factors of two.
Fix a run length \(r\). Every sufficiently large interval
\((X,X+X^{21/40}]\) contains \(r\) consecutive primes
\(p\) such that every order \(4p\) in the run admits a real Hadamard
matrix. The run can span less than any fixed iterated logarithm of
\(X\) for sufficiently large \(X\). The proof combines the short-interval
construction at \(p-1\), Miyamoto's theorem and a prime-cluster sieve.
In the same interval there are also \(r\) pairwise coprime odd composite
indices \(m\), each giving \(H(4m)\), within a span bounded independently
of \(X\). Each index can be required to have at least \(s\) distinct prime
factors, for any fixed \(s\). Both results allow exclusion of the earlier
multiplicative manuscript's stated seeds and products. The interval
length can be divided by any fixed power of \(\log X\), using the
prime distribution estimate of Alweiss and Luo.
[Proof and scope](proofs/clusters_of_hadamard_orders.md)

For an odd prime power \(q\), write \(q-1=2^v t\) with \(t\) odd.
If the paper's packet construction reaches length \(t\) at width
\(2^w\), a bordered matrix gives order \(4q\,2^{\max(0,w-v)}\).
Every factor of two in \(q-1\) thus offsets one bit of packet width.
The proof also combines several prime powers in one matrix. For
\(m=\prod_{i=1}^r q_i\) the resulting order is \(2^{r+1+g}m\),
where \(g\) is the largest excess \(\max(0,w_i-v_i)\) among the
factors. The product applies in particular to squarefree \(m\).
[Proof, product, and iteration](proofs/dyadic_miyamoto_lift.md) ·
[Exact matrix checks](tests/test_dyadic_miyamoto_lift.py)

For sufficiently large prime powers \(q\equiv3\bmod4\), a different
border gives a sign square at order \(4q\) with at least \(2q+6\)
squared singular values exactly \(4q\). Splitting a pair of field
sequences keeps one Fourier sector exact. In the other sector we
attain the required integer sums and can repair any prescribed
\(\lfloor\log_2((q-1)/2)/32\rfloor\) displacements simultaneously.
The remaining correlations determine whether the matrix is Hadamard.
For primes \(q\equiv19\bmod24\), a parity equation rules out completion
on these supports. Splitting both field words changes the supports. For
any fixed odd \(d\mid(q-1)/2\) and all sufficiently large such \(q\),
the new sign square satisfies every power equation on the quotient
of order \(d\), as well as the entire first sector. This includes
the previously obstructed quotient of order three.
[Construction and remaining error](proofs/split_szekeres_border.md) ·
[Both Gram matrices checked directly](tests/test_split_szekeres_border.py)

At every sufficiently large odd \(q\), the quaternary Legendre
equations can be met on any chosen cyclic quotient of \(C_{q-1}\)
of order at most \(q^{1/4}/4\). At prime cycle length \(p\), another
construction can prescribe the first \(\lfloor c\sqrt p\rfloor\)
coefficients of each binary word at \(X=1\) modulo \(p\), for fixed
\(c<1\). Exact completion from these coefficients still requires
control of the number of failed displacements in the same words.
[Quaternary quotient equations](proofs/quaternary_legendre_projections.md) ·
[Binary word moments and recovery](proofs/cyclic_prime_moments.md)

At every sufficiently large multiple of four \(n\), a largest
absolute-determinant \(n\)-minor of a suitably chosen Hadamard
donor admits a linear number of strictly determinant-increasing
single-sign flips. Coordinated changes in several rectangles can
improve the initial determinant by a factor of at least
\((1-o(1))e^{-d}\sqrt{d!}\), where the donor has order \(n+d\)
and \(d\sim(\log_2 n)/10\). A further construction edits every row
and column, with a full-rank change, and still gains a factor of
\(\exp(\tfrac12d\log d-O(d))\). Its total of \(O(nd)\) edits falls
below the proved distance from this crop to any exact endpoint.
[Single flips and coordinated changes](proofs/cubic_sign_decoder.md#a-linear-sequence-of-determinant-increases-from-a-maximum-minor)

At every sufficiently large multiple of four \(n\), another crop has
a Hadamard corner of order \(d=(\log n)^{o(1)}\), with \(d\to\infty\).
Repairing its \(d\) deficient directions by the prescribed quaternion
map costs \((L/2+o(1))n^{3/2}\) sign changes, where \(1\le L\le2\).
Following the specified orthogonal map on the remaining directions to
operator error \(n^{1/3}\) costs
\((1/\sqrt{2\pi}+o(1))n^{3/2}\sqrt d\) changes. A sign matrix at the
latter cost attains error \(n^{1/4+o(1)}\). Orthogonality on the
remaining directions is open. Over all sign matrices the smallest
operator distance to this particular real orthogonal target, scaled
to have squared singular values \(n\), has order \((nd)^{1/4}\).
[Exact repair of the panels](proofs/sparse_panel_transport.md) ·
[Distance to the orthogonal map](proofs/panel_tracking_distance.md)

For a rectangular hole with orthogonal exterior rows and columns, the
original prime-by-prime test recovers the unique sign corner when one
panel has full rank and the two finite-field kernels rule out every
candidate denominator. The corank-one extension gives a finite test
even when two real completions remain. [Original test](proofs/exterior_denominator_test.md) ·
[Recovery code](code/exterior_denominator_test.py) ·
[Corank-one extension](proofs/two_panel_denominators.md#finite-tests-including-one-undetermined-direction) ·
[Exact reconstructions](tests/test_two_panel_denominators.py)

At every sufficiently large order \(n=4m\), explicit rational matrices
with odd numerators and Gram \(nI\) admit a sequence of
\(\Theta(\log n)\) simultaneous changes of their row and column bases.
Every step divides the common denominator by three and lowers the
sum of the denominator exponents in Smith normal form. At the end
only four Smith factors have denominators. All four still have height
of order \(\sqrt n\). An integral endpoint would have entries \(\pm1\).
The trace and symmetric part exclude such an endpoint under further
orthogonal conjugations of these frames. A signed column permutation
leaves that orbit and preserves the entire denominator profile.
[Two-sided descent](proofs/ternary_frame_descent.md) ·
[Which denominators decrease](proofs/ternary_denominator_profile.md) ·
[Exact checks](tests/test_ternary_denominator_profile.py)

There is also a symmetric starting matrix at each sufficiently large
multiple of four. It has trace zero and square \(nI\), so its positive
and negative eigenvalues have equal multiplicity. Its real orthogonal
conjugacy class contains every symmetric Hadamard matrix of order \(n\)
with trace zero, if one exists. The construction admits a logarithmic
number of denominator reductions within that class. A proof that the
class contains a sign matrix at each such order is still missing.
Using the nearby symmetric orders from the short-interval manuscript,
one can reach a rational conjugate whose entries all lie within
\(n^{-1/2+o(1)}\) of a sign. The signs recovered by rounding form a
principal submatrix of the larger Hadamard matrix. If \(d\) coordinates
were deleted, its squared Frobenius distance from the real orbit is
\((1+o(1))nd\).
[Symmetric construction](proofs/symmetric_ternary_frames.md) ·
[Uniform approximation at each order](proofs/symmetric_ternary_frames.md#approximating-all-the-entries-at-a-prescribed-order)

At every sufficiently large \(4\mid n\), a symmetric donor can
be chosen with a prescribed principal Hadamard corner of size
\(d\sim c\log_2 n\) for any fixed \(0<c<1/8\). Upon deleting the
corner, exactly \(d\) eigenvalues drop in magnitude to \(\sqrt d\).
There is a symmetric sign repair that restores all \(d\) magnitudes
to \(\sqrt n\), keeps trace zero, and leaves the others within
\(O(n^{1/4}\log n)\) of \(\sqrt n\). Whether the remaining directions
can all be repaired in the same square is open.
[Principal corner](proofs/symmetric_prescribed_corner.md) ·
[Repair theorem and rounding algorithm](proofs/symmetric_panel_repair.md)

An entrywise error at most \(c/n\) from a real square with Gram \(nI\)
certifies its nearest signs at sufficiently large orders for every
fixed \(c<2\). The leading constant is sharp for unrestricted frames.
For the panel-repaired squares the congruences of their Gram defects
give a larger guarantee for every fixed \(c<4\).
[Unrestricted rounding and bounded repairs](proofs/entrywise_orthogonal_rounding.md) ·
[Improved test after panel repair](proofs/symmetric_panel_repair.md#a-larger-entrywise-stopping-radius-after-panel-repair)

If the symmetric Gram defect has row sum zero, every row has at most
two nonorthogonal partners, and fewer than \(3n/4\) rows have a
partner, all remaining failures occur in four-cycles. A repair that
keeps every already-correct direction fixed then reduces exactly to
signing a smaller prescribed support as a weighing matrix.
[Four-cycle repair criterion](proofs/symmetric_cycle_repair.md)

For any fixed \(\gamma<3\sqrt2\) and all sufficiently large
admissible \(n\), a sign square with Gram defect of rank at most
two and fewer than \(n+\gamma\sqrt n\) nonorthogonal row and column
pairs yields an exact Hadamard matrix after testing at most four
rectangle flips. The hypotheses concern the same square.
[Rank-two repair theorem](proofs/rank_two_rectangle_gap.md) ·
[Finite controls](tests/test_rank_two_rectangle_gap.py)

Squarefree odd parts preserve the order of magnitude of the
fixed-valuation count. At each fixed \(v\ge3\) the same lower bound
holds in every fixed residue class that contains odd squarefree
integers, even if the class forces a prime divisor. In intervals
\((X,X+D]\) with \(X^{17/30+\epsilon}\le D\le X\) the lower bound
is a constant times
\(D(\log\log X)^{\lfloor11(v-2)/7\rfloor}/\log X\).
[Counting proof and precise conditions at \(v=2\)](proofs/fixed_dyadic_coverage.md#squarefree-odd-parts-in-prescribed-residue-classes)

For every odd prime \(p\) outside the class \(-1\bmod16\), order
\(64p^{2j}\) has a Hadamard matrix for every \(j\ge1\). More generally,
at multiplier \(2^{2^s-2}\) the construction covers all but one of the
\(2^s\) odd classes modulo \(2^{s+1}\), for every \(s\ge2\).
Consequently any integer exponent \(E(p)\) tending to infinity, however
slowly, suffices at orders \(2^{E(p)}p^{2j}\) for a set of primes of
relative density one, simultaneously for all \(j\). The proof uses the
cyclotomic difference families of Leung, Ma and Schmidt.
[Construction and density estimate](proofs/cyclotomic_prime_square_multipliers.md) ·
[Exact matrix tests](tests/test_cyclotomic_prime_square_multipliers.py)

If \(a\) is any fixed odd integer, a single power of two also suffices
for every odd part \(au^4\). A packet of width \(k\ge8\) and exact length
\(a\) supplies a four-variable orthogonal design of order \(ka\).
Substituting the four matrices obtained from the Muzychuk–Xiang
difference set gives order \(k a u^4\) for every odd \(u\).
For a seed with a fixed-point-free involution on both axes, a separate
construction preserves the involution under the same multiplication.
[Packet construction and proof](proofs/packet_order_multipliers.md) ·
[Involution and complementary pairs](proofs/involution_golay_multiplier.md)

At every multiple of four \(n\ge536\), we can decide whether a given
\((n-7)\)-by-\((n-7)\) square \(A\) of signs belongs to a Hadamard
matrix of order \(n\). It does exactly when \(nI-AA^{\mathsf T}\) has
rational rank at most seven. The criterion allows both borders to be
missing and keeps every supplied entry. Its proof first recovers seven
sign columns from the Gram matrix, then completes the seven remaining
rows by Verheiden's theorem. If the largest singular value of \(A\) is
at most \(\sqrt n\), either five or seven suffices as the modulus for
the rank test. An exact
solver reconstructs an order-548 matrix from a shuffled corner and
checks every pair of rows. Producing a corner with the required rank
at each sufficiently large order remains open.
[Completion criterion](proofs/sign_core_border_completion.md) ·
[Proof for six and seven columns](proofs/six_column_sign_factor.md) ·
[Rank modulo seven](proofs/seven_column_modular_rank.md) ·
[Rank modulo five](proofs/seven_column_rank_modulo_five.md) ·
[Solver](code/sign_core_border_completion.py) ·
[Independent Hamming-distance check](tests/test_sign_core_border_completion.py)

For every sufficiently large multiple of four \(n\), the short-interval
theorem also supplies a sign square \(Y\) with both Gram matrices
congruent to \(nI\) modulo seven. There is a Hadamard order \(h=n-g\)
with \(0\le g\le2^{O(3^{\log^*n})}\) for which at least \(n-2g\)
singular values of \(Y\) equal \(\sqrt h\). Every corner formed by
deleting seven rows and seven columns passes the rank test modulo
seven. When the construction enlarges the donor, all of these corners
retain a pair of rows too close in Hamming distance for completion.
[Construction and lower bound on the number of edits](proofs/nearby_modular_sign_corners.md) ·
[Exact verification](tests/test_nearby_modular_sign_corners.py)

For a density-one set of integers \(m\), a different construction at
\(n=4m\) gives a sign square with squared operator norm \(n+\Delta\),
where \(0<\Delta\le 2^{C3^{\log^*n}}\). Every off-diagonal row or
column inner product has magnitude at most \(\Delta\), and the fraction
of nonorthogonal pairs tends to zero on both axes. The same square
passes the seven-column modular rank test after any seven rows and
columns are deleted, using a prime divisor of \(m\). The real norm
excess persists under every such deletion. This identifies what the
pair probability and modular tests still leave uncontrolled.
[Density-one theorem and explicit pair bound](proofs/modular_corners_density_one.md)

At every sufficiently large multiple of four \(n\), there is a square
of signs \(H\) with \(H+H^{\mathsf T}=2I\) and at least
\(c n^{2/3}\) rows each perpendicular to every
other row. The columns with those same indices are each perpendicular
to every other column. Their common principal block is a skew Hadamard
matrix. With \(k\) indices chosen this way, the square has at least
\(2k\) singular values equal to \(\sqrt n\). Orthogonality on the
remaining \(n-2k\) dimensions is the condition still needed for a
Hadamard matrix at the prescribed order. A second version allows
the arrows of any tournament on up to \(c'n^{1/3}\) vertices to be
specified in advance. A separate symmetric construction gives
\(c n/\log n\) globally orthogonal indices at the same orders.
[Skew construction](proofs/skew_orthogonal_stars.md) ·
[Finite replay](code/skew_orthogonal_stars.py) ·
[Symmetric construction](proofs/multiscale_anchors.md)

For any fixed \(\eta>0\), every sufficiently large multiple of four
also admits a symmetric sign square with order
\(n/(\log n)^{1+\eta}\) rows perpendicular to every other row and
with **all** singular values within relative error
\(O_\eta((\log n)^{-\eta/4})\) of \(\sqrt n\). The corresponding
columns are perpendicular to every other column. This controls the
spectrum of the same square in which the rows are exact. Orthogonality
among all the remaining rows is open. An exact test on the class sums
shows why repeating the last rounding step with the same margins
cannot produce full orthogonality. There is even a distribution with
the same prescribed rows in every draw and \(\mathbb E[Z^2]=nI\)
exactly for which **every** draw has positive Gram error. These
first-moment and spectral estimates therefore allow success probability
zero.
[Construction and proof](proofs/conditioned_symmetric_clean_rows.md)

At every order \(n=4m\), there is an invertible sign square \(H\)
with a prescribed pairing of **all** its columns such that
\(H^{\mathsf T}H(e_u+e_v)=n(e_u+e_v)\) for each pair \(\{u,v\}\).
The two columns in a pair are orthogonal, and their sum is perpendicular
to every column outside the pair. The same holds for every pair of
an independently prescribed row matching on that same square.
At all sufficiently large orders one can make at least
\(2n/3-n^{1/2+o(1)}\) singular values equal to \(\sqrt n\) exactly.
In a separate symmetric construction
at every sufficiently large order, all but \(n^{1/2+o(1)}\) sites
can be paired with this property. The remaining sites also split into
classes whose indicators satisfy the same Gram equation.
[Complete column matching](proofs/exact_packet_subspace.md#a-complete-matching-of-exact-column-pair-directions) ·
[Two-sided construction and count](proofs/exact_packet_subspace.md#at-least-two-thirds-of-the-singular-values-up-to-a-square-root-error) ·
[Symmetric construction](proofs/exact_packet_subspace.md#exact-pair-directions-on-all-but-a-square-root-scale-of-sites)

For freely chosen directions, the cubic construction gives an
invertible sign square at every sufficiently large multiple of four
with at most \(O(n^{2/3})\) singular values different from
\(\sqrt n\). A construction from weighing matrices gives at most
\(n^{3/4+o(1)}\) exceptions while keeping the largest singular value
at most \((1+o(1))\sqrt n\). Its symmetric variant gives at least
\(n/2-n^{4/5+o(1)}\) eigenvalues of each sign \(+\sqrt n,-\sqrt n\).
[Cubic construction](proofs/exact_bulk_cubic_balance.md) ·
[Ordinary weighing construction](proofs/paley_gram_defect.md) ·
[Symmetric weighing construction](proofs/low_rank_gram_completion.md)

The weighing matrix has order \(n+d\) and squared row length exactly
\(n\). Choosing one sign for all the zeros in each retained row
cannot give a Hadamard matrix at the deletion sizes used here.
Allowing each zero its own sign still places strong restrictions on
which rows can be deleted. A deterministic choice groups most
deletions into complete layers and uses the deleted columns themselves
to sign the holes. This restores every singular value to relative
error \(o(1)\) at order \(n+e\), where \(e=o(d)\). At order \(n\)
the leading Gram error comes from the final \(e\) columns. Exact
completion at the prescribed order remains open.
[Obstructions and the sharp deletion scale](proofs/weighing_crop_completion.md) ·
[Repair of complete layers](proofs/repairing_deleted_layers.md) ·
[Symmetric reduction to a smaller equation](proofs/aligned_weighing_crop.md)

After the first matching is exact, the sums from a second matching
that links the pairs in a single cycle determine the entire remaining
Gram error. Achieving their required lengths and inner products on
the same square would prove full Hadamard existence at its order.
[Two matchings and the reconstruction formula](proofs/exact_packet_subspace.md#two-matchings-and-an-exact-finishing-test)

With \(c''\sqrt n\) marked indices, one can also choose a distribution
on completions of the prescribed rows and columns. They stay perpendicular
to every other row and column on their respective axes in every draw.
The mean row and column Gram matrices both equal \(nI\). Individual
inner products between unmarked rows can have either sign, so this
mean does not determine the probability of a Hadamard matrix.
[Mean Gram with prescribed rows and columns](proofs/triangle_tournament_completion.md#the-conditional-mean-gram-with-prescribed-stars)

At every sufficiently large prescribed multiple \(n\) of four, there
is an integer matrix with both Grams exactly \(nI_n\) and at most
\(n\,2^{C3^{\log^* n}}\) entries outside \(\{-1,1\}\). The construction
starts with a smaller Hadamard order from the short-interval theorem.
One can also arrange at least \(n/2-O(2^{C3^{\log^* n}})\) signs in
each row and each column. Eliminating all zeros would give a Hadamard
matrix at the prescribed order.
[Integer construction](proofs/integral_near_sign_frames.md) ·
[Sign counts on individual rows and columns](proofs/redistributing_integral_exceptions.md)

A different construction controls every row and column at once. For
every sufficiently large multiple of four \(n\), it gives an integer
matrix with both Gram matrices equal to \(nI\) and at most
\(n^{4/5+o(1)}\) entries outside \(\{-1,1\}\) in each row and each column.
[Proof and exact replay](proofs/integral_frames_every_line.md)

At each sufficiently large prescribed multiple of four \(n\), we can
fix \(r\ge cn/\log n\) orthogonal sign rows, draw another \(r\)
perpendicular rows, then draw a further \(r\) perpendicular to all
the rows seen so far. At both draws, conditional on the previous
batches, the expected squared length of the projection of a unit
vector onto the new rows is the same in every direction of the
remaining space. The argument works for any fixed number of batches,
with a constant depending on their number. A version that recalculates
the second moment after each individual row allows a growing number of
steps. At orders \(n\equiv4\bmod8\), the division into copies in this
proof can support only \(O(n/\log n)\) rows using local Hadamard bases.
[Successive batches](proofs/rich_prefix_extension.md#taking-many-rows-in-each-successive-draw) ·
[Individual draws](proofs/rich_prefix_extension.md#successive-exact-second-moments-after-a-long-prefix) ·
[Rank bound](proofs/rich_prefix_extension.md#how-many-rows-can-use-these-local-hadamard-bases)

A different construction starts from any three prescribed orthogonal
sign rows at a sufficiently large order \(n\) divisible by four.
It samples \(n/2-O(n^{21/40})\) further rows perpendicular to
the given three and to one another. The expected projection onto
their span is a scalar multiple of the projection onto the complement
of the prescribed rows. A different choice gives a batch of
\(n/2-O(n/\log n)\) with the same projection property. After that
entire batch is revealed, at least \(c_\eta n^{13/60-\eta}\) more
mutually perpendicular rows can still be added, for every fixed
\(0<\eta<13/60\).
More generally, for a prescribed \(k\)-row frame, normalize the
first row and count the \(2^{k-1}\) possible column patterns. If
the least count \(f_*\) exceeds an absolute constant, one can draw at
least \(cf_*\) further rows with the stated projection property.
[Nearly half the order from a triple](proofs/rich_prefix_extension.md#nearly-half-the-order-from-every-prescribed-triple) ·
[Further rows after the batch is revealed](proofs/rich_prefix_extension.md#a-near-half-batch-that-can-still-be-extended-after-it-is-revealed) ·
[Linear-size batches and the role of the pattern counts](proofs/rich_prefix_extension.md#a-batch-proportional-to-the-least-column-multiplicity)

At every sufficiently large \(n\equiv4\bmod8\), we can prescribe a
panel of \(n/2-O(n^{21/40})\) entire rows and as many columns and
complete their entries to a sign square orthogonal modulo eight. For
the stated Paley panels, such a square is a real Hadamard matrix
exactly when its corner satisfies two systems of integer linear
equations. Whether some choice of panels admits a solution at
every such order remains open.
[Proof, count and construction](proofs/binary_completion_of_a_join.md) ·
[Binary constructor](code/theta_border.py)

A projection can reduce a packet's width while preserving its Gram
matrix. Even allowing the row and column spaces to vary at each
position of the cycle, the two operations of the paper with these
projections give only \(O_{v,\epsilon}(X^\epsilon)\) orders up to
\(X\) at each fixed two-adic valuation \(v\). Intermediate outputs
used in another packet operation must again be packets, and the
final width is a power of two. Even if we add new seed lengths, the
construction still misses infinitely many orders \(4m\) with \(m\)
odd whenever the number of seed lengths up to \(X\) is
\(O(X^{1/4-\delta})\) for some \(\delta>0\).
[Width reduction and its limits](proofs/packet_width_compression.md)

If each position retains a different number of coordinates, a further
arithmetic constraint comes from the rectangular sign blocks. For a
donor of length \(a\) and an output of order \(n\), the denominator
of \(n/(2a)\) in lowest terms is at most four. In particular, at order
\(4p\) with \(p\) an odd prime, either \(p\mid a\) or \(a\le8\).
[Unequal dimensions at different positions](proofs/packet_width_compression.md#can-different-positions-retain-different-numbers-of-coordinates)

One can also prescribe a residue class for an odd index \(m\) and
ask for order \(4m\) itself. For every fixed even modulus \(D\), odd
residue \(a\), and \(0<\delta<13/30\), each interval \((X,X+H]\)
with \(X^{17/30+\delta}\le H\le X\) contains
\(\gg_{D,\delta}H/\log X\) such indices \(m\equiv a\bmod D\).
In intervals of length at least \(X^{5/8+\delta}\) one can obtain
whole arithmetic progressions of any fixed length, prescribing the
residues of both the first index and the common difference. The
difference can vary within its prescribed class.
[Proof for odd indices and progressions](proofs/odd_index_residue_coverage.md)

For intervals of length \(X^{9/10}\) the modulus may grow as a small
power of \(X\). There is an absolute \(\eta>0\) such that for every
even \(D\le X^\eta\), each such interval inside \([X,2X]\) contains
certified indices \(m\) in every odd class modulo \(D\). Their orders
\(4m\) lie outside the earlier fixed-631 product closure. This includes
classes whose members share a divisor with \(D\). For every odd prime
\(\ell\le X^\eta\) and fixed \(0<\rho<1\), at least \((1-\rho)\ell\)
classes modulo \(\ell\) each contain \(\gg_\rho X^{9/10}/(\ell\log X)\)
such indices in every one of these intervals.
[Uniform lower count for every modulus](proofs/odd_index_residue_coverage.md#every-odd-residue-for-every-modulus-up-to-a-small-power)

After excluding the prime-square construction in that note and the
orders obtained from the earlier manuscript's fixed designs and
product rules, two further families give
\((1.90307\ldots+o(1))H/\log X\) distinct odd indices \(m\) in
every such interval, counting each order \(4m\) once.
[Families, overlaps and leading coefficient](proofs/odd_index_residue_coverage.md#counting-additional-odd-indices-after-removing-the-prime-square-family)

These additional orders also occur in much finer residue classes.
Fix \(L\to\infty\) with \(L\le\log X\), and take the even moduli
between \(X/(L\log X)\) and twice that value. Choose a pair
\((D,a)\) uniformly from these moduli and their odd residues,
counting each pair once. For any nonnegative \(w=o(L)\),
the probability that its class contains more than \(w\) distinct
additional indices in \((X,2X]\) tends to one. At the smaller scale
\(D\le X^{1/2-\eta}\), almost every even modulus has certified
indices in every odd class.
[Count in a typical class](proofs/odd_index_residue_coverage.md#the-number-of-indices-in-a-typical-residue-class) ·
[All residues at most moduli](proofs/odd_index_residue_coverage.md#every-odd-residue-for-almost-all-larger-moduli)

The index itself can be prime. For every fixed \(k\ge1\), \(\epsilon>0\)
and \(0<\delta<13/30\), each interval \((X,X+D]\) with
\(X^{17/30+\delta}\le D\le X\) contains at least
\(D/(\log X\,(\log^{(k)}X)^\epsilon)\) primes \(p\) giving a real
Hadamard matrix of order \(4p\), for all sufficiently large \(X\).
The same lower bound holds for symmetric matrices.
[Prime-index count](proofs/miyamoto_williamson_coverage.md#prime-indices-from-the-short-interval-paper)

At each prime \(p\) used in the ordinary count, all three consecutive
multiples of four \(4(p-1),4p,4(p+1)\) have real Hadamard matrices.
Doubling the power-of-two modulus imposed on \(p-1\) ensures that
both the middle and the right-hand matrices can be chosen symmetric.
[Construction and count of triples](proofs/miyamoto_williamson_coverage.md#three-consecutive-admissible-orders)

The prime centers themselves satisfy a local counting formula.
For the sufficient power of two \(T\) on \(p-1\), take odd moduli
\(D\) between \(X/(TL\log X)\) and twice that value. Outside
a fraction \(O(L^{-1/2})\) of the reduced modulus–residue pairs,
the number of centers is
\((1+O(L^{-1/4}))X/(\varphi(T)\varphi(D)\log X)\).
[Prime centers and the three symmetry choices](proofs/miyamoto_williamson_coverage.md#prime-centered-triples-in-almost-every-large-residue-class)

The small gap also gives a construction at a prescribed order \(4\mid n\).
One can choose \(d\to\infty\), \(d=(\log n)^{o(1)}\), with Hadamard
matrices at both \(d\) and \(n+d\), and arrange one as a corner of the
other. The \(n\)-square left after deletion has exactly \(d\) deficient
singular directions on either axis. A fixed-margin diffusion repairs
all of these directions exactly and fixes a normalized border. Its
binary endpoints have at least \(d+2\) exact directions at squared
singular value \(n\). With probability at least \(1-2n^{-2}\) all
the singular values differ from \(\sqrt n\) by at most
\(O(n^{1/4}\sqrt{d\log n}+\log n+d)\). Orthogonality on the remaining
directions is still open.
[Prescribed corner, repair and normalized diffusion](proofs/prescribed_hadamard_corner.md)

At every sufficiently large \(n=4m\), prescribe any
\(\lfloor n^{1/3}\rfloor\) columns in a short-gap Hadamard crop.
They can all be made perpendicular to every other column by replacing
\(O(n^{2/3}\log n)\) rows. More generally the cost for \(h\) prescribed
columns and donor gap \(d\) is \(O(h^2\log n+hd)\) in the stated range.
A separate test shows why one cannot always remove the extra powers of
two by projecting the donor onto four directions at each position.
[Prescribed-column repair](proofs/donor_order_descent.md#making-prescribed-columns-perpendicular-to-every-other-column) ·
[Four-channel projection](proofs/packet_fibre_obstruction.md#putting-the-obstruction-at-any-prescribed-length)

At every odd length \(m=2r+1\ge513\), four binary words can have
any prescribed odd sums \(g_i\) with \(\sum g_i^2=4m\) and zero total
cyclic autocorrelation at each shift from \(\lceil r/2\rceil\) to \(r\).
At all sufficiently large odd lengths the same four words can also
give exact zeros at the first \(\lfloor c r^{2/5}\rfloor\) shifts
for an absolute \(c>0\). The shorter interval can be placed anywhere
below \(2^{-15}r\), and one may prescribe any fixed number of such
intervals, with a constant depending on their number. For arbitrary
shifts below that cutoff the proof allows any \(\lfloor c'r^{2/7}\rfloor\)
choices. On this mask with the two plane orientations tied, exact
zeros at just eleven short shifts force at least \(r/132-O(1)\)
nonzero correlations between \(r/6\) and \(r/3\). This rules out
completing either pivot by searching longer over the same signs.
[Upper interval and construction](proofs/singleton_wrap_correlations.md#the-entire-upper-half-of-the-shifts-with-prescribed-sums) ·
[Prescribed shifts and translated intervals](proofs/singleton_wrap_correlations.md#extending-the-initial-interval-by-filtering-two-golay-words) ·
[Four-square interpolation](proofs/singleton_wrap_correlations.md#four-square-interpolation-for-the-remaining-correlations) ·
[Exact cyclic replay](code/singleton_wrap_readout.py)

At sufficiently large odd lengths these words can also have zero
total correlation in every pair of opposite residue classes modulo
any fixed \(Q\). At a prime \(p>r+4\) an integral solution to the
corresponding norm and congruence equations would recover all the
signs. On this mask those equations have no integral solution for
large \(m\), even though they are soluble after allowing denominators
supported on any one chosen odd prime other than \(p\).
[Fixed grids and simultaneous zeros](proofs/singleton_wrap_fourier_grids.md) ·
[Eleven short shifts and the forced failures](proofs/singleton_wrap_fourier_grids.md#eleven-initial-zeros-force-nonzero-middle-correlations) ·
[The growing-prime criterion](proofs/singleton_wrap_fourier_grids.md#a-single-prime-test-that-would-give-the-full-matrix)

With the two orientations tied, paired shifts \(u,u+j\) in an interior
positive run of this mask satisfy \(R(u)+R(u+j)\equiv8j\pmod{16}\)
for pivot \(j=1,2\). Allowing the two orientations to vary independently
in the original one-section mask preserves the four prescribed sums and
all upper-half zeros. At every sufficiently large odd length it also
makes the correlations divisible by sixteen from \(r/6+O(\sqrt r)\)
to \(r/3-O(\sqrt r)\). For a given quartet whose correlations already
pass modulo eight, an exact solver varies both signs on the fixed mask
and axes. It decides whether the prescribed row sums and
divisibility by sixteen at every nonzero shift can hold together. A
Hadamard matrix requires each of those correlations to vanish.
[Paired shifts](proofs/singleton_wrap_fourier_grids.md#a-positive-run-detects-an-integral-obstruction) ·
[Independent orientations and the middle interval](proofs/singleton_wrap_correlations.md#independent-orientations-in-the-two-walsh-planes) ·
[Orientation criterion](proofs/singleton_wrap_fourier_grids.md#testing-the-row-sums-together-with-all-the-parity-equations) ·
[Solver](code/singleton_orientation_lift.py)

For every sufficiently large odd \(m\), four symmetric sign words
realize any prescribed odd sums \(g_i\) with \(\sum_i g_i^2=4m\).
Their total cyclic correlation vanishes at any chosen set of up to
\(c(m/\log m)^{1/4}\) shifts. On the same words every nonzero shift
has correlation divisible by sixteen and of magnitude at most
\(C\sqrt{m\log m}\). Two locally variable bits give a unit change
in the mean of one chosen correlation after division by sixteen.
Fourier inversion gives simultaneous integer zeros on the chosen set.
The corresponding sign-square result extends to every sufficiently
large order divisible by four. For the uniform choice of the free
bits in this construction, conditioning on the four sums gives
an expected number of exact shifts of order \(\sqrt m\). For shifts
drawn from a fixed arithmetic progression of length proportional to
\(m\), one can specify up to \(c\sqrt{m/\log m}\) shifts in advance
and attain zero at every one. For this larger set of \(k\) shifts the
bound on the remaining correlations is \(O(\sqrt{mk\log m})\).
The chance that a uniform draw in the interval construction gives
a full quartet, conditional on the sums, is at most \(\exp(-c' m)\).
[Symmetric construction and proof](proofs/symmetric_cyclic_correlations.md#prescribing-exact-shifts-while-keeping-all-the-congruences) ·
[Prescribed shifts in an arithmetic progression](proofs/progression_exact_correlations.md) ·
[Sampling estimate](proofs/symmetric_cyclic_correlations.md#prescribing-the-next-bit-on-a-positive-fraction-of-the-shifts) ·
[Physical replay](code/symmetric_mod16.py)

Eight missing ordinary rows can be completed exactly when the
integer nullspace of the prescribed rows contains a vector with
every coordinate odd. For a prefix \(P\), this amounts to deciding
whether \(Pz=P\mathbf1/2\) has an integer solution. With nine to
eleven missing rows one can first extend the prefix until eight
are missing. A separate norm congruence characterizes completion
in odd rationals with denominators powers of a prescribed odd prime.
[Eight-row criterion](proofs/eight_row_completion.md) ·
[Integer decision procedure](code/eight_row_completion.py) ·
[Reduction from nine to eleven rows](proofs/theta_lattice_completion.md#eight-to-eleven-missing-rows) ·
[Rational completion](proofs/theta_lattice_completion.md#rational-completion-at-a-prescribed-prime)

For mutually orthogonal rows with entries in \(\{1,i,-1,-i\}\) and
even width \(N\), every prefix with at most three missing rows
completes in that alphabet. With four or five missing rows, such a
completion exists precisely when the paired real rows can be
completed to a real Hadamard matrix of order \(2N\). At five missing
rows the first new row has at most 256 candidate pivot assignments.
[Quaternary completion theorem](proofs/quaternary_prefix_completion.md) ·
[Exact algorithm](code/quaternary_prefix_completion.py)

When \(c\ge8\) rows are missing at order \(4m\), consider the sign
directions perpendicular to all the retained rows. Any two distinct
such directions are orthogonal to each other if every prime factor
of \(m\) exceeds \(c^{c/2}/2^{c-1}\). Finding \(c-7\) then suffices
for completion by the seven-row theorem.
[Angle and denominator criterion](proofs/theta_lattice_completion.md#when-the-prime-factors-of-the-order-force-eligible-rows-to-be-perpendicular)

A different test recovers missing sign rows directly from differences
of columns of the residual Gram matrix. At every order \(4\mid n\),
existence is equivalent to finding an orthogonal array missing
\(\lfloor\log_2 n\rfloor+1\) rows that passes this test. For any
given full matrix a random deletion of \(c\) rows passes with
probability at least \(1-(2^{c-1}-1)/n\) for \(3\le c<n\).
[Column pairs and uniqueness of the completion](proofs/theta_lattice_completion.md#recovering-a-logarithmic-number-of-missing-rows-from-column-pairs)

For any \(n\)-square crop of an order-\(n+d\) Hadamard matrix, with
\(d^2=o(n)\), a full Hadamard endpoint would have to differ from the
crop in at least \((1/\pi-o(1))n\sqrt d\log(n/d^2)\) entries.
At the small gaps furnished by the dyadic construction, even reducing
the squared Gram error by a fixed fraction takes this order of edits.
[Distance from every crop and the required motion on its saturated directions](proofs/crop_edit_distance.md)

At the same prescribed orders, one can protect
\((\tfrac12-o(1))\log_2 n\) actual rows and as many columns while
repairing the donor directions. Every protected line is orthogonal to
every other line on its axis. Independent Brownian rounding in the
resulting blocks has probability at most \(\exp(-c n^{1/4})\) of
producing a Hadamard endpoint. Starting at a fixed donor mean, another
continuous martingale chooses the protected lines during the process.
It reaches the stated number on both axes with probability
\(1-O((\log n)^{-5/2})\).
[Several protected lines and the pair-failure estimate](proofs/multiple_donor_anchors.md) ·
[Choosing the lines during the diffusion](proofs/adaptive_donor_contacts.md)

A coupled diffusion from the fractional matrix decreases the trace
deficit \(\operatorname{tr}(nI-XX^{\mathsf T})\) at unit speed. Its
row Gram increases at every time and its normalized margins stay fixed.
In an initial phase both Grams improve on \(n-O(\log n)\) directions
on every path. At a new spectral contact the unconstrained Brownian
angle almost surely fixes a singular-vector partner incompatible with
any sign matrix. For the proposed sparse first disk the cube excludes
every angle at the cap for all sufficiently large orders. Spreading the
motion over more coordinates permits contact with the cap, but a uniformly
random choice of that subspace almost surely gives no compatible angle.
[Coupled diffusion and arithmetic at a contact](proofs/capped_gram_diffusion.md)

A diffusion can instead choose its next contact from complete sign lines.
For every sufficiently large \(4\mid n\), it starts at the constant
normalized core, fixes at least \(c\sqrt{n/\log n}\) full sign columns,
and then installs \(\lfloor n/2-n/\log n\rfloor\) sign rows in total.
Each installed line is perpendicular to every other line on its axis.
Both Grams increase along every path. The row words come from the
classical partial Hadamard bound. The argument supplies compatible
columns and continuous paths through the successive contacts. The
remaining block has fractional entries.
[Diffusion with prescribed rows and columns](proofs/prefix_gram_diffusion.md#keeping-the-same-columns-through-successive-row-contacts)

At every sufficiently large multiple of four, the diffusion can reach
more than \(n/2+c n/\log n\) independent directions of exact
orthogonality. One version installs \(a=n/2-O(n^{21/40})\) complete
sign rows and then \(q\asymp n/\log n\) complete sign columns. Their
positions are fixed in advance and their unfilled signs are chosen
during the process. The row and column constraints account for
exactly \(a+q\) singular values at \(\sqrt n\). Every fixed row is
perpendicular to every other row, and likewise for columns. The
unfixed entries are fractional. [Construction and continuous path](proofs/diffusion_across_half.md) ·
[Split into nearby Hadamard orders](proofs/partial_row_join.md)

A second version arranges the columns so the diffusion can continue
after crossing half. For every fixed \(0<\eta<13/60\), it can then
install at least \(n^{13/60-\eta}\) further complete sign rows in any
order, choosing their larger-panel signs during the run. All the
fixed columns stay orthogonal to every other column. The row count
alone remains below half. [Rows available after the crossing](proofs/diffusion_across_half.md#installing-further-ordinary-rows-after-crossing-half)

The diffusion can now finish at a **fully signed square** after these
choices. At every sufficiently large \(4\mid n\), one construction
supports at least \(n^{1/5}\) additional row choices after the crossing
and makes every one of the selected rows orthogonal to every row of
the signed endpoint. It also allows any subset of \(c\sqrt n\) further
column positions. A different choice of widths gives
\(\asymp_\epsilon n^{13/30-\epsilon}\) globally orthogonal rows and
as many globally orthogonal columns in the same square, for each
fixed \(0<\epsilon<1/20\). Every installed word survives the rounding.
The terminal mean is exactly the starting fractional square of the
rounding stage. Inner products between two unmarked lines still require
an estimate to prove Hadamard existence.
[Signed endpoints and the choice of widths](proofs/sign_rounding_after_half.md) ·
[Choices on both axes](proofs/two_axis_after_half.md) ·
[Rounding with two prescribed sets of inner products](proofs/weighted_line_rounding.md)

A different signing at a fixed set of columns gives bounds on **unmarked
pairs of both kinds in the same square**. At every sufficiently large
\(4\mid n\), the diffusion keeps \(n/2-o(n)\) installed orthogonal sign
rows and has, for each fixed \(\varepsilon>0\), row-pair failure
\(O_\varepsilon(n^{-1/4+\varepsilon})\) and column-pair failure
\(O_\varepsilon(n^{-1/8+\varepsilon})\). Independent signs with the
same entry means make a uniform mixed pair orthogonal with probability
\(1/8+o(1)\). The correlated diffusion raises this to \(1-o(1)\).
These rates describe the prescribed frame. Unrestricted sign squares
already have smaller pair-failure bounds. A version with exact design
margins retains a power saving on both axes. A row-only variant can
also keep additional rows chosen after the crossing.
[Two-axis construction and diffusion identity](proofs/correlated_pairs_after_half.md) ·
[Design margins](proofs/correlated_pair_margins.md) ·
[Additional row choices](proofs/correlated_rows_after_half.md)

The first signing leaves roughly \(n/2\) disjoint nonorthogonal pairs,
each between a source row and its assigned partner. A signed permutation
of \(d=b-a\) suffix columns repairs these pairs at every large order.
For the rows that retain this repair, at least a constant times \(n^2/d\)
other pairs fail. There is a restriction on any exact completion of
the order-\(a\) Hadamard corner. When \(d=o(a)\), at least three
quarters of the \(b\) rows under it must differ on the first \(a\)
coordinates from every signed corner row in more than \(d/256\)
positions. This holds for every choice of the larger halves.
[Pair repair and necessary head changes](proofs/matched_pair_rotation.md)

A continuous diffusion can change signs in **every column** while
keeping all \(a=(n-d)/2\) assigned row pairs perpendicular throughout,
with \(d\asymp n^{0.98}\). The last \(d\) rows are mutually
orthogonal. At every sufficiently large \(4\mid n\),
each middle row ends at distance at least \(n^{1-\varepsilon}\) from
every signed native row in each of its two panels, for any fixed
\(\varepsilon>0\). A uniform pair on either axis has probability
\(O_\varepsilon(n^{-c_\varepsilon})\) of ever having nonzero inner
product, for some \(c_\varepsilon>0\). This estimate still exceeds
the inverse-linear bound needed to prove existence. A necessary
condition is that the fixed upper rows and the fixed bottom rows
also be perpendicular to each other. This can be tested before the
first Brownian step.
[Diffusion in every column](proofs/distributed_two_panel_diffusion.md) ·
[Independent row choices and limitations on changing a few rows](proofs/two_panel_diffusion.md) ·
[The two source matrices](proofs/two_panel_motion.md)

Copying \(d\) source rows into the bottom bank leaves exactly \(d\)
failed upper–bottom pairs, one per copied row. A diffusion can move
those failures to a different set of labels at each exit. Every exit
still has \(d\) failures. A second construction repairs all \(d\)
original pairs and keeps one prescribed upper row perpendicular to
the entire bottom bank throughout the path. The other upper rows
still have to satisfy their cross equations at the same exit.
[The fixed matching](proofs/copied_bottom_cross_pairs.md) ·
[Moving the bottom rows](proofs/moving_bottom_cross_pairs.md) ·
[Repairing all matches and a prescribed star](proofs/star_preserving_diffusion.md)

At \(n\equiv4\bmod8\), the original switches on whole fibres force at
least \(n^{1.02-o(1)}\) failed column pairs. Both panels can have
full binary rank in their change masks while preserving the assigned
orthogonalities. An exact endpoint at these orders also requires
changes outside the allocated head blocks.
[Binary rank and the remaining head equations](proofs/binary_rank_two_panel.md)

In an exact completion of the same corner, express a lower head \(x\)
as \(v=Ax^{\mathsf T}/a\) in the smaller Hadamard basis. At most \(d\)
of the \(b=a+d\) heads can have coefficient denominator below
\(\sqrt{a/d}\). A distinct basis exceeding this bound exists at the
smaller width for every sufficiently large target order. Choosing
compatible suffix signs remains open.
[Denominator bound and construction of a second basis](proofs/head_basis_denominators.md)

One can also construct further sign rows once a chosen pair of source
matrices has supplied its whole initial list. At every sufficiently
large \(4\mid n\), choose source widths \(a+b=n\) with
\(d=b-a\asymp n/\log n\). Use all \(a\) rows of the smaller matrix.
For each fixed \(0<\eta<13/60\), a single pairing of the source rows then
admits at least \(n^{13/60-\eta}\) further mutually perpendicular sign
rows. At every stage there are many compatible choices, even with
\(\asymp\sqrt d\) complete columns already fixed in the fractional
square. The total number of guaranteed rows is still below \(n/2\).
At \(n\equiv4\pmod8\), crossing half in this join requires independent
changes to the smaller-panel heads as well.
[Source rows and sign corrections](proofs/sign_row_join_extension.md) ·
[Independent choices, diffusion and the restriction on the heads](proofs/diffusion_from_extendible_join.md)

For some absolute \(\delta>0\), at every sufficiently large \(4\mid n\)
a controlled diffusion can choose \(t\ge n^\delta\) further orthogonal
sign rows whose smaller parts differ in at least \(n^{2\delta}\) entries
from every signed row of the smaller source. Brownian noise selects the
signs during the process, while \(\asymp\sqrt d\) complete columns stay
fixed. The new rows can change many signs independently because the
corresponding changes on the two panels cancel in each required inner
product. The total guaranteed row count remains below \(n/2\).
[Construction](proofs/independent_join_masks.md#polynomially-many-changes-to-each-head) ·
[Diffusion and its energy curve](proofs/independent_join_masks.md#choosing-the-new-rows-during-a-continuous-diffusion)

Two bounds explain where the proof stops. A common set of \(s\)
larger-panel columns on which every pivot is orthogonal to the other
retained rows permits at most \(ds/(b-s)\) pivots. Even if all the
larger-panel signs are free, crossing half with the stated Walsh
source requires \(d/2-o(d)\) new smaller parts at distance greater than
\(\lfloor(\log_2 n)/1000\rfloor\) from every signed native row, outside
a density-zero set of orders. The diffusion attains the required
distance for the \(t\) rows above.
[Common column sets](proofs/diffusion_from_extendible_join.md#how-far-the-suffix-masks-must-move-to-reach-half-the-order) ·
[Distance bound](proofs/diffusion_from_extendible_join.md#how-close-can-the-new-heads-stay-to-native-rows)

There is also an absolute \(c>0\) such that a nonsingular sign square
at every sufficiently large order \(4\mid n\) has at least \(cn\)
rows and \(cn\) columns each orthogonal to every other line on its axis.
The construction prescribes a sum in each block. With these sums the
failure probability of a uniform row or column pair stays above an
absolute positive constant, even after rerandomizing the signs within
the blocks.
[Construction](proofs/linear_design_anchors.md) ·
[Nonsingular filling](proofs/full_rank_design_anchors.md)

For fixed \(s\ge3\) and every sufficiently large multiple of \(4^s\),
a sign square has a positive fraction of fully orthogonal rows and
columns and a failure probability of order \(n^{-1+3/(s+1)}\) for a
uniform pair on either axis. The constant fraction may depend on \(s\).
The estimate applies to a fully signed square and remains above the
\(1/(n-1)\) existence target.
[Simultaneous sign-line counts and pair estimates](proofs/spatial_design_anchors.md)

The earlier construction gives a polynomial-time planner in the bit length
of the odd part. Its sufficient exponent is \(O((1+\log\log(3q))^3)\).
The smooth-summand generator above finds the three summands by finite
search, which can take longer.
[Polynomial-matrix identities and planner](proofs/complementary_matrix_orders.md) ·
[Earlier complementary-word construction](proofs/complementary_channel_bootstrap.md) ·
[Four-word construction](proofs/yang_complementary_orders.md)

A construction that matches low binary digits in unequal blocks gives
a sufficient exponent of \(0.482(\log\log q)^3\) for all sufficiently
large odd \(q\).
There is also a short-interval result at a prescribed smaller exponent.
For every fixed \(0<\eta<1\), if \(s\ge C_\eta(1+\log\log X)^2\),
then \([X-X^\eta,X]\) contains an odd \(q\) giving a full real
Hadamard matrix of order \(2^s q\). One may prescribe \(q\) in any odd
residue class modulo \(2^R\) with \(1\le R\le c\log X/(1+\log\log X)\).
[Exact exponent construction](proofs/low_bit_packet_orders.md) ·
[Short intervals at exact valuation](proofs/approximate_packet_energy.md#exact-orders-in-short-intervals-at-a-prescribed-power-of-two)

With \(\eta\) and \(A>0\) fixed, the smooth-summand construction also
puts a run of at least \((\log X)^A\) consecutive odd parts in every
\([X-X^\eta,X]\). They all yield Hadamard orders at any prescribed
dyadic exponent \(s\ge 2^{C_{\eta,A}\sqrt{\log\log\log\log X}}\).
[Run of odd parts at the same exponent](proofs/friable_packet_orders.md#short-intervals-at-a-prescribed-dyadic-exponent)

At exponent two, symmetric half-order inputs to the Seberry–Yamada
construction give symmetric Hadamard matrices of order \(4p\) for
primes in a specified dyadic progression. Its Williamson-type
quadruples also give ordinary order \(4bp\) for any odd \(b\)
admitting Cooper–Wallis \(T\)-matrices, including the manuscript's
input \(b=631\). The proof counts distinct orders in intervals and
compares the family with the direct Paley constructions.
[Exact orders at low two-adic valuation](proofs/miyamoto_williamson_coverage.md)

For every odd prime power \(q\), a symmetric Hadamard matrix of order
\(g(q-1)/2\), with \(g\) a power of two, gives four Williamson-type
matrices of order \(g^2q\) and an ordinary Hadamard matrix of order
\(4g^2q\). The four output matrices are pairwise amicable.
[Block construction for both odd residues](proofs/amicable_prime_power_lift.md)

Let \(r(n)\) be the maximum number of mutually orthogonal sign rows
of length \(n\). There are now two uniform estimates.

* At every order \(n\) divisible by \(2^s\) for sufficiently large \(s\),
  one normalized sign square has exact design margins and sets of at least
  \((1-\epsilon_s)n\) mutually perpendicular rows and columns on their
  respective axes. Given any desired missing fraction \(0<\eta<1/2\),
  \(s=\lceil C3^{\log^*(1/\eta)}\rceil\) suffices for
  \(\epsilon_s\le\eta\), independently of the odd part. A uniform
  pair of distinct rows, or of distinct columns, fails orthogonality
  with probability at most \(2\epsilon_s\).
  [Proof and counts in intervals](proofs/scalar_group_dyadic_rows.md)
* For any fixed \(A,E>0\), in every interval of length \(H\) on
  the positive axis, all but \(O_{A,E}(H/(\log H)^E)\) admissible
  orders have \(r(n)\ge n(1-(\log H)^{-A})\) for large \(H\).
  The constants are independent of where the interval lies.
  The proof also gives a rational square of Gram \(nI\) with that
  many complete sign rows and complete sign columns.
  [Transfer within progressions](proofs/scalar_group_uniform_intervals.md) ·
  [Ramanujan sums and exceptional orders](proofs/scalar_group_ramanujan_intervals.md)

For an order chosen uniformly among the multiples of four in \([N,2N]\),
the latter estimate also gives an ordinary sign square with these two
orthogonal sets and exact design margins. One can encode the prescribed
rows and columns in a strictly fractional core. Every nearest binary
vertex retains all of them, even after a sufficiently small perturbation
of the core. [Nearest rounding at almost every admissible order](proofs/partial_frame_margins.md#nearest-rounding-at-almost-every-admissible-order)

At every sufficiently large multiple of four, the group construction
can now add one ordinary sign row and one ordinary sign column at
the same step. At a smaller width \(M\), supply any two orthogonal
sign frames, of sizes \(u_r,u_c\). The construction uses all their
words and obtains \(\ell u_r+1\) mutually orthogonal rows and
\(\ell u_c+1\) mutually orthogonal columns in a single sign square.
The added row can be made perpendicular to every other row, and
the added column to every other column, in that same square.
On iteration each added word produces \(\ell\) descendants
at the next step. If both input frames have all \(M\) rows, fixing
both sets of lifted words prevents a Hadamard completion. Keeping
every grouped row would require opening at least
\((1/4-o(1))n\) physical columns to changes, even to fit one
of the omitted physical rows. [Necessary changes](proofs/scalar_group_released_entries.md) ·
[Gram and rank bounds](proofs/scalar_group_wings.md#how-large-is-the-gram-error-for-a-sign-filling) ·
[Matching integer inner products](proofs/scalar_group_extra_row.md) ·
[Pointwise row transfer and iteration](proofs/scalar_group_row_iteration.md) ·
[Joint row and column construction](proofs/scalar_group_two_axis_extension.md)

More generally, suppose a sign square has prescribed complete rows
that are mutually orthogonal and prescribed complete columns with the
same property. If the unfilled rectangle has area at least \(64n\),
one can keep every prescription and make one of those rows and one
of those columns perpendicular to all other labels on their respective
axes. An integer flow fills the rectangle. Normalizing and deleting the
chosen row and column gives a binary square with every row and column
sum \(n/2-1\). [Proof for even orders](proofs/partial_frame_margins.md)

At every sufficiently large multiple of four, these exact margins are
compatible with a failure probability of \(O(n^{-2/3})\) on each axis
of the same square. In the simplest construction many rows are almost
equal, and the number of failed pairs on each axis is
\(\Theta(n^{4/3})\). A second construction retains the upper bound
while making every pairwise Hamming distance \(n/2+o(n)\) on both
axes. Repeated labels still force \(\Theta(n^{4/3})\) failures on
each axis. For each fixed \(J>0\) its rank is at least
\(n-O_J(n/(\log n)^J)\).
[Construction with exact margins](proofs/fixed_margin_pair_bound.md) ·
[Rank and uniform inner products](proofs/flat_fixed_margin_pairs.md) ·
[Choosing the auxiliary prime](proofs/prime_reciprocal_margin_width.md)

The earlier density-one proof counts representations using two Paley
inputs. At the lengths it covers, duplicating distinct rows to fill
the square gives row-pair failure probability at most
\(2/((n-1)(\log n)^A)\). The duplicate rows force enough column
failures to keep the mixed probability at or above its stopping threshold.
[Density-one theorem and proof](proofs/scalar_group_density_one.md) ·
[Fourier approximation](proofs/scalar_group_prime_fourier.md) ·
[Mean-square estimate for primes](proofs/scalar_group_prime_variance.md)

At a relative-density-one set of admissible lengths the two prime
inputs can also be chosen so that the last \(M\) columns of the
prescribed row frame have an orthogonal sign tail of the required
height \(w\). For any fixed \(J>0\) the difference \(k=w-M\) can
be of order \(M/(\log n)^J\). Once this tail is chosen, all real
completions are parametrized by one orthonormal basis of its
\(k\)-dimensional orthogonal complement. An explicit integer
criterion tests whether any of these completions consists entirely
of signs. When the two natural groups of rows and columns are
each made internally orthogonal using the displayed two-sided
prescription, at least \((1-o(1))nM/k\) pairs between the groups
fail on each axis.
[Compatible sign tails and cross-pair count](proofs/scalar_group_compatible_tail.md) ·
[Exact completion criterion with only rows prescribed](proofs/scalar_group_one_wing.md)

At these density-one lengths, the deleted groups can be chosen so the
squared length of every nonzero vector in the contrast lattice exceeds
both the required \(w/k\) and any prescribed fixed power of \(\log n\).
For a proposed tail with fixed column labels, a finite-field test
determines all relative column signs that satisfy a necessary condition
for completion. Independent sign choices instead produce more than
\(wM/16\) failed row pairs with probability tending to one. Once the
tail signs are fixed, \(k\) rows and \(k\) columns determine the entire
remaining block. Existence of a sign choice giving a full Hadamard
matrix at these orders remains open.
[Choosing the deleted groups](proofs/scalar_group_deletions.md) ·
[Choosing the relative column signs](proofs/scalar_group_tail_code.md) ·
[Reconstruction from the smaller square](proofs/scalar_group_one_wing.md#determining-the-completion-from-a-square-of-signs)

For odd \(m>1\), a separate sufficient condition for an ordinary
Hadamard matrix of order \(4m\) uses two ternary matrices of order
\(2(m-1)\) with complementary supports. Their two row Gram equations
determine the sign border. Existence of these ternary matrices for
all sufficiently large odd \(m\) remains open.
[Four fixed coordinates and the exact symmetry hypothesis](proofs/four_fixed_coordinates.md)

The [function-field theta argument](proofs/function_field_theta_kernel.md)
works at a prescribed order \(4m\) with unrestricted sign matrices.
Additive characters of functions in characteristic two specify the
residue classes in an integer theta series. Its coefficient at \(nI\)
counts the evaluations giving ordinary Hadamard matrices. The note
derives a sufficient estimate using point counts on quadratic covers,
and a second test that can detect a single successful evaluation.
Uniform positivity of that coefficient remains open.

A [pair-count bound](proofs/gram_pair_threshold.md) applies to every square
sign matrix. A failed matrix has at least \(n\) nonorthogonal pairs when
the row and column counts are added. Thus a sampler with random-pair
failure probability below \(1/(n-1)\) proves existence at that order.
For \(4\mid n\) and \(n\ge16\), the same threshold holds even if one
omits every pair whose inner product is \(2\bmod4\) and has absolute
value at least \(2\sqrt n\). This applies to arbitrary ordinary sign
squares. On any square whose rows all have the same weight parity and
whose columns all have the same weight parity, it counts every
nonorthogonal pair. [Proof of the smaller pair test](proofs/parity_pair_window.md)

How many entries must move together in a diffusion from the center?
For a continuous martingale with binary endpoints, suppose each
independent Brownian direction moves at most \(k\) cells. At every
admissible order the probability of producing any Hadamard matrix is
at most \(2\exp(-n/(ek))\). The strict mixed-pair bound is also
unattainable when \(k/n\le c_*\), where \(c_*\simeq0.18668\)
solves \(c_*(1+\log(1/c_*))=1/2\). Allowing drift of bounded total
variation gives a related estimate. When the sum of the coordinate
drift variations is \(o(n)\), success probability tending to one
requires \(k\ge(1-o(1))n\). With as many as
\(2(n-1)\) cells moving in two rows, a fixed-margin diffusion can
reproduce the pair counts of any given regular binary core.
[Local covariance and the mixed-pair bound](proofs/local_diffusion_hadamard_probability.md) ·
[Drift and coordinated row motion](proofs/coordinated_margin_diffusion.md)

Starting at the constant center, a diffusion can choose its next orthogonal
row using only the rows already installed. It has Brownian motion along
faces, followed by an outward drift on the last edge of the label and sign
choices. The full Gram energy decreases weakly along every path and falls
by exactly \(n^2\) per installed row. The terminal choice is uniform over
all eligible rows. A continuous martingale in the sign cube that ends at
sign matrices and starts with positive energy needs some upward fluctuations
to have a positive chance of reaching a Hadamard matrix.
[Diffusion and energy calculation](proofs/coordinated_margin_diffusion.md#a-diffusion-with-decreasing-energy-along-every-path) ·
[Martingale obstruction](proofs/prefix_gram_diffusion.md#a-consequence-for-martingales-ending-at-sign-squares)

A trapped frame can also be repaired without giving back any Gram energy.
Fix \(\epsilon>0\) and take \(k-1\le(3/8-\epsilon)n\). For every sufficiently
large multiple of four, a continuous fixed-margin diffusion can move between
the canonical squares of **any two normalized \(k\)-row frames** while keeping
every singular value fixed. Earlier rows may become fractional along this
path. Choosing the destination from a classical partial Hadamard matrix then
allows the process to reach \(n/2-o(n)\) perpendicular sign rows. The
near-half frame supplies the destination. For a change of just one row,
the other rows can stay fixed up to height \(n/2-O(\sqrt n)\) under the
explicit bound in the one-row proof.
[Changing the whole frame](proofs/isospectral_frame_buffers.md) ·
[Changing a single row](proofs/isospectral_row_exchange.md)

One can instead sample a square of side \(n-1\), leaving one whole
row and column to be filled. Count a pair when its inner product
has magnitude greater than one. If fewer than \(n-\sqrt{2n}\) pairs
are counted across both axes, none fail, and the line products of
the sampled core give its Hadamard border. Deleting an optimally
chosen row and column of a sign square can be evaluated for all
\(n^2\) choices in cubic time. The explicit all-order upper bound on
the core pair-failure rate still exceeds the scale required for
existence by a power of a logarithm. [Core gap, selection rule and attainable bound](proofs/odd_core_pair_test.md)

There is a second test for two independent draws from one law on sign
words of length \(n\), with repeats included. A failure probability
below \(1/(n-8)\), for \(4\mid n\) and \(n>8\), yields an orthogonal
set of at least \(n-7\) words. Verheiden's theorem completes it to a
Hadamard matrix. Under that word-law hypothesis, even if only
independent samples are available, \(O(n\log n)\) words suffice to
recover a verified matrix with probability at least one half,
uniformly in the gap below the threshold.
[Independent-word criterion](proofs/gram_pair_threshold.md#drawing-two-independent-sign-words) ·
[Recovery proof](proofs/iid_word_recovery.md)

The sampling argument also applies to independent draws of whole frames.
At \(4\mid n\), \(n>8\), suppose each draw supplies \(k\) mutually
orthogonal sign rows of length \(n\). Choose a uniform row from one draw.
If its probability of having a nonorthogonal partner anywhere in a
second draw is below \(k/(n-8)\),
the collected rows can be completed to a Hadamard matrix.
[Proof and finite sampling bound](proofs/sampling_orthogonal_frames.md)

At orders \(n\equiv4\bmod8\) the fixed-margin model admits the
non-strict test \((n-1)\sqrt{p_rp_c}\le1\). Even at equality, a draw
is Hadamard with probability at least \(1-(1+2/n)^{-1/2}\).
In a different model with \(L\) disjoint variable rectangles acting
on fixed orthogonal subspaces, successful rectangles from different
draws can be combined. With equal expected failure counts per rectangle
the sufficient mixed threshold becomes \(p_n<L/(n-1)\). Finding a
sampler with both this structure and this estimate remains open.
[Fixed-margin estimate](proofs/gram_pair_threshold.md) ·
[Combining draws](proofs/gram_pair_equality.md#taking-successful-rectangles-from-different-draws) ·
[Testing the CRT row spaces](proofs/crt_packet_sign_bases.md)

In the full fixed-margin space, ending a sampler with a uniformly chosen
legal switch gives at least \(2n-8\) failed pairs in expectation for
\(n\ge80\), whatever the starting law. Five uniform rectangle proposals
that hold on invalid rectangles also exceed the threshold at all
sufficiently large orders. If a particular state has \(S\) failed pairs,
all switches that could keep or lower \(S\) lie on an explicitly
enumerable list of \(O(S^2)\) rectangles. At \(S=O(n)\) their share
of the legal rectangles is \(O(n^{-2})\).
[Drift, move selection and iteration](proofs/signed_birkhoff_walk.md#how-a-legal-switch-changes-the-number-of-failed-pairs)

There is a deterministic choice of switches that makes any prescribed
row perpendicular to every other row. It fixes the prescribed row.
If \(d_b\) is its excess intersection with row \(b\) in the binary core,
the minimum number of switches is \(\tfrac12\sum_{b\ne a}|d_b|\).
One already clean row and one already clean column may be protected
throughout. A condition on their joint sign patterns allows larger sets
to be protected. The total number of failed pairs can rise while the
chosen row is being repaired.
[Optimal repair of a prescribed row](proofs/fixed_margin_anchor_transport.md)

At every sufficiently large order \(n=4m\) with \(m\) odd, a single
fixed-margin repair can make \(\lfloor\log(n)/20\rfloor\) additional
rows and as many columns perpendicular to all their peers. Each axis
retains its \(O(n^{-12/25})\) pair bound during the switches. The
unchanged part of the original block forces an actual lower bound of
order \(n^{-13/25}\) along this path.
[Simultaneous repair and its limits](proofs/simultaneous_margin_transport.md)

There is a reason for repairing the two sets together. At orders
\(n\equiv12\pmod{16}\), starting with four protected rows and four
protected columns, the earlier sufficient condition on pattern
indicators cannot be preserved through any nested enlargement to
\(K\) rows and \(C\) columns with \(2KC<n\).
[Scope of the pattern condition](proofs/anchor_pattern_obstruction.md)

A labelled Hadamard matrix can be recovered in \(O(n^3)\) integer
operations from any sign square in which fewer than \(n/2\) entries
have changed. A test on each proposed row uses the original input.
The output receives a full Gram check.
[Sharp decoding radius](proofs/hadamard_decoding_radius.md)

The decoder also recovers a Hadamard matrix when the maximum of
\(|u^{\mathsf T}(X-H)v|\) over all sign vectors \(u,v\) is below \(n\).
Around each normalized Hadamard matrix of sufficiently large order,
the number of fixed-margin inputs in this region is
\(\exp(\Theta(n^{4/3}))\). Under uniform sampling the probability of
reaching one of these regions still depends on how many centers exist.
[Counting the recovery regions](proofs/inverse_decoder_neighbourhoods.md)

At every sufficiently large multiple of four, a symmetric sign square
has \(p_r=p_c=O((\log n)^5/(n\log\log n))\) and an average squared
inner product of order \(n/(\log n)^4\) on distinct rows. All but
\(O(n/(\log n)^4)\) singular values equal \(\sqrt{n'}\), where
\(n-n'\) is of order \(n/(\log n)^4\). This difference forces at least
order \((\log n)^4\) failed partners per row on average.
[Construction and bounds](proofs/crt_pair_spectral_concentration.md)

For one full-rank construction, even reaching \(O(1/n)\) mixed
pair-failure probability requires changing at least
\((1/2-o(1))n^2\) entries in expectation. This holds for any choice
of repair and every sufficiently large multiple of four.
[Edit bound from repeated row patterns](proofs/crt_pair_rank.md#how-many-entries-must-change-to-reach-the-pair-threshold)

At **every sufficiently large multiple of four**, there is a symmetric
sign matrix of rank \(n-o(n)\) with
\[
 p_r=p_c=O\!\left(\frac{(\log n)^{5/2}\log\log n}
                       {n\sqrt{\log\log\log n}}\right).
\]
The construction adds a border to a large principal block. In an
auxiliary coordinate with \(p^4\) positions, at most \(4p^2\) positions
can contribute a failed border pair for a given starting position.
Whenever \(64\nmid n\), the number of pairs forced by the adjoining
rectangle gives a matching lower bound for every sign filling around
this principal block. At every sufficiently large multiple
of \(16\), sharing one spatial coordinate with the smaller sign
rectangles gives \(O((\log n)^2(\log\log n)^8/n)\) at rank \(n-o(n)\).
[All-order probability estimate](proofs/crt_auxiliary_fourier_planes.md) ·
[Lower bound for arbitrary fillings](proofs/crt_auxiliary_fourier_planes.md#a-lower-bound-for-every-filling-around-the-same-principal-block) ·
[Fourier calculation for the border](proofs/crt_auxiliary_fourier_panels.md) ·
[Transfer from the principal block](proofs/crt_pair_transfer.md) ·
[Proof for multiples of sixteen](proofs/crt_shared_klein_rectangles.md)

In the all-order Fourier square, replacing selected pairs of rows by their
means erases at least \(n^2/(\log n)^d\) signs for an absolute \(d\).
Given the fractional square and the original candidate matching, a
polynomial-time calculation recovers both rows in each retained pair up
to exchange. Every signed endpoint has the input square's pair counts.
[Recovery from paired row means](proofs/paired_row_recovery.md)

When \(64\nmid n\), the large core in this transfer has no singular
value equal to \(\sqrt n\). Any orthogonal completion would require
\(n-o(n)\) such singular values. Even an arbitrary real border cannot
complete this core, and any successful repair must change entries in
at least \(n/2-o(n)\) core rows and as many core columns.
[Completion and repair bound](proofs/crt_core_completion.md)

At every sufficiently large multiple of \(2^{28}\), the diagonal blocks
can also be chosen to make the whole square nonsingular. In this version
both failure probabilities are \(O((\log n)^3(\log\log n)^7/n)\).
[Invertible construction](proofs/crt_invertible_private_rectangles.md)

A different choice gives a **nonsingular symmetric** sign square at
every sufficiently large multiple of four with
\[
 p_r=p_c=O\!\left(\frac{(\log n)^5}{n\log\log n}\right),\qquad
 \max_{i\ne j}|\langle r_i,r_j\rangle|=
 O\!\left(\frac{n\sqrt{\log\log n}}{(\log n)^2}\right).
\]
Here \(r_i\) denotes row \(i\). Every pair of distinct rows has
Hamming distance \(n/2+o(n)\). When \(n\equiv4\pmod8\), rows in two
copies at the same spatial position differ on a multiple of four
entries. Their inner product is consequently \(4\bmod8\), which
gives a matching lower bound on the failure rate for these squares.
[Bounds for the same matrix](proofs/crt_flat_pair_bound.md) ·
[Full-rank proof](proofs/crt_tagged_full_rank.md) ·
[Compatible Hadamard blocks](proofs/crt_pair_probability.md)

At every sufficiently large multiple of four, one nonsingular sign square
has at least \(n-O(n^{2/3})\) singular values exactly \(\sqrt n\), and
both row-pair and column-pair failure probabilities are \(O(n^{-1/3})\).
Two auxiliary Paley factors tune the block sizes at each prescribed
order. For the explicit leading square, every choice of border signs
still leaves pair failure \(\Omega(n^{-2/3})\) on each axis.
The Gram matrix also rules out an exact real border for any of the
permitted amicable signings.
[Construction and border equations](proofs/exact_bulk_cubic_balance.md) ·
[Uniform choice of widths](proofs/reciprocal_paley_product_tuning.md)

A different signing and border control the sizes of the exceptional
singular values. At every sufficiently large multiple of four one
invertible sign square has all but \(O(n^{2/3}\sqrt{\log n})\)
singular values exactly \(\sqrt n\). At most \(O(n^{21/32})\) fall
outside a relative error of \(O((\log n)^{-1/2})\); the upper bound
holds for every singular value. The border uses the Hadamard columns
perpendicular to the directions already supplied by the chosen signs.
The last crop still has small singular values.
[Construction and estimates](proofs/cubic_border_singular_values.md) ·
[One-sided width estimate](proofs/reciprocal_paley_product_tuning.md#a-one-sided-shrinking-window)

Choosing the border at its final width also controls the smallest
singular value. At every sufficiently large \(n=4m\) there is a sign
matrix for which every singular value is within relative error
\(O(n^{-1/4096})\) of \(\sqrt n\), and all but
\(O(n^{2/3+1/2000})\) equal \(\sqrt n\) exactly. In the same matrix,
\(\asymp n^{1/3-1/2000}\) rows are each orthogonal to every other row,
and as many columns have that property. Normalizing one of each gives
a binary core with every row and column sum equal to \(2m-1\).
To get a Hadamard matrix the remaining intersections of distinct core
rows would all have to equal \(m-1\). This last step remains open.
[Construction at the prescribed width](proofs/cubic_full_spectrum.md) ·
[Exact margins and the power bound](proofs/cubic_fixed_margins.md) ·
[Direct Gram checks](tests/test_cubic_full_spectrum.py)

For exact completion there is a choice of the native signs that reduces
the two Gram conditions to **one equation**. Given the widths at any
sufficiently large \(n=4m\), seek a skew integer matrix \(S\) and a
rectangular sign matrix \(B\) such that
\((n-1)I+S^2=TBB^{\mathsf T}\). An explicit congruence modulo \(2T\)
then forces all the prescribed native signs, and a lattice test on \(B\)
forces the signs in the remaining corner. At every such order one can
choose \(B\) passing the lattice test and solve the equation with a
rational skew \(S\). Finding an integral solution in the prescribed
residue class remains open. With the original ordering of the tensor-product
donor, every exact sign border would require at least order \(gK\) changes
to the donor, where \(g\) is its height and \(K\) is the block size at one
conference site. The small perturbation used for the rational construction
cannot meet the integer condition in that ordering. For a replacement
border, the equations between sites determine all native blocks from one
reference block. At order 28 the original test recovers a known matrix.
[Border distance and the reference-block test](proofs/cubic_skew_wing.md#how-far-an-exact-border-must-be-from-the-product-donor) ·
[Common quaternion symmetries](proofs/cubic_skew_rational_completion.md#the-same-quaternion-action-on-the-native-signs-and-the-rational-completion) ·
[Single equation and residue class](proofs/cubic_skew_wing.md) ·
[Rational solution at all large orders](proofs/cubic_skew_rational_completion.md) ·
[Lattice criterion](proofs/skew_corner_lattice.md) ·
[Exact order-28 replay](tests/test_cubic_skew_wing.py)

The choice of symmetry matters for this equation. At \(n\equiv4\bmod8\),
repeating the same skew block on four conference sites forces four
singular values of any exact border to be small compared with \(\sqrt g\).
Using sites in pairs instead gives an approximation at every sufficiently
large multiple of four. A single sign matrix attains the polynomial
singular-value bounds above, uses one border and its negative transpose,
and satisfies the lattice test. Its top rows split into groups of
\(2T\) mutually orthogonal rows, as do the corresponding columns.
The native equation holds on the diagonal
and modulo \(4T\) in every entry. Any nonzero residual then has an
eigenvalue at least \(4T\) and one at most \(-4T\). The available bound
does not force that residual to vanish.
[Four-site obstruction](proofs/cubic_skew_wing.md#why-four-identical-conference-sites-exclude-a-well-conditioned-border) ·
[Paired sign construction](proofs/cubic_skew_rational_completion.md#a-paired-native-signing-with-the-prescribed-number-of-large-modes) ·
[Precision needed for exact completion](proofs/cubic_skew_rational_completion.md#how-close-would-force-an-exact-completion)

The four-site choice also admits a different rational solution. Cropping
two frequency bands of a tensor-product Hadamard matrix differently gives
a sign border whose small singular values fit the required multiplicities.
This border retains the strict norm bound needed for rational completion.
The integer equations coupling distinct conference sites remain open for
it. [Four-site border with prescribed small singular values](proofs/cubic_quaternion_residue_wing.md#a-saturated-wing-with-prescribed-small-singular-values)

Two related constructions give different forms of partial orthogonality.
In one sign square at every sufficiently large admissible order,
at least \(c n^{2/3}/\log n\) rows are each orthogonal to every other
row, as are that many columns, with at least \(n-O(n^{2/3})\) singular
values exactly \(\sqrt n\). A separate construction achieves exact
rational orthogonality with denominators that are powers of two and
retains literal signs on all but \(O(n^{5/3}(\log n)^4)\) entries.
Its choice of diagonal blocks forces some entries away from the sign
alphabet. [Many exact rows and columns](proofs/cubic_many_clean_fibres.md) ·
[Dyadic completion and its diagonal restriction](proofs/cubic_rational_kernel.md)

There is a separate choice of signs for which native pairs with
different conference labels are exactly orthogonal on both axes.
It bounds the proportion of failed pairs by \(O(n^{-1/3+1/1000})\)
and the squared Frobenius norm of the Gram defect by
\(O(n^{8/3-1/1000})\). This choice still leaves some small singular
values. [Physical pair counts and spectral estimates](proofs/cubic_spectral_pair_balance.md)

The earlier [crop construction](proofs/exact_bulk_singular_values.md)
loses at most \(n^{3/4+o(1)}\) exact singular directions. With its original
widths every crop has pair failure at least \((1-o(1))t/n\) on each axis,
where \(t\asymp n^{1/4}\). Changing the widths and signs allows every
pair within an individual group to be repaired on both axes. Pairs
between groups still impose equations.
[Crop lower bound](proofs/exact_bulk_crop_obstruction.md) ·
[Repair within groups](proofs/aligned_exact_bulk_crop.md) ·
[Alternative simultaneous bound](proofs/exact_bulk_sparse_pairs.md) ·
[Rank and pair counts](proofs/gram_rank_pair_probability.md) ·
[Pair counts weighted by the defect projection](proofs/gram_leverage_pair_probability.md)

If a set of row labels and a set of column labels meet every failed
pair on their respective axes, all signs outside their common rectangle
can be preserved in a rational orthogonal repair. For a sign repair
it suffices that the integer span of the retained rows on the missing
columns contains twice every coordinate vector. Those lattice relations
force the missing entries to be odd; the column norms then force signs.
For independent signs the lattice condition holds simultaneously on
all narrow panels with exponentially high probability. Its probability
for a sampler giving the required orthogonal rows and columns is open.
[Sign completion and the conditional probability estimate](proofs/pair_cover_sign_completion.md)

A weaker arithmetic test excludes the denominator primes one at a time.
Either side of the corner may exclude a given prime. Below half the rows
and columns there is always a common prime at which the homogeneous tests
on both sides admit a nonzero residue.
[Prime-by-prime criterion and exact recovery](proofs/exterior_denominator_test.md) ·
[Half-width obstruction](proofs/exterior_denominator_obstruction.md)

There is a pair test on ordinary sign squares at every sufficiently large
multiple of four. Choose a fixed positive fraction of orthogonal columns
by randomly matching signed rows from prime-field Paley matrices. With
probability \(1-e^{-cn}\) over these columns, every sign completion that
keeps them orthogonal to the remaining columns is either Hadamard or
fails on a fixed positive fraction of row pairs. The test still works
if a sufficiently small fraction of the chosen columns acquire a
nonorthogonal partner. For each fixed \(\varepsilon>0\), the panel
sizes can be chosen to give an explicit filling with row-pair failure
at most \(\varepsilon\) and column-pair failure \(O_\varepsilon(1/n)\).
The fraction of protected columns then depends on \(\varepsilon\). This filling
has a rank deficit of three per protected column, so it always fails.
The probability of producing a Hadamard matrix with other fillings
remains open. [Sign sampler and detection bound](proofs/ordinary_paley_pair_sampler.md) ·
[Simultaneous bounds and rank](proofs/paired_paley_panel_bounds.md)

At every sufficiently large multiple of four we can now sample odd
integer squares for which a uniform pair detects any failure with
probability at least an absolute constant, outside an exponentially
small set of exteriors. A fixed positive fraction of complete rows
and columns consist of signs and are orthogonal to all the other lines.
The unfixed integer entries can be chosen jointly. If their rule gives
pair failure tending to zero, the probability of a full Hadamard matrix
tends to one. The independent integer rule has pair failure bounded
away from zero and misses the target. The required upper estimate for
a correlated choice remains open.
[Sampler and pair bound](proofs/paley_pair_sampler.md) ·
[Keeping nearly a third of the square's rows and columns](proofs/large_paley_pair_sampler.md) ·
[Solving the integer equations](proofs/integral_paley_join.md) ·
[Random row lattices](proofs/random_paley_row_lattice.md)

At every sufficiently large multiple of four, two cropped Paley
panels give nearly \(n/2\) prescribed orthogonal sign rows and
nearly \(n/2\) prescribed orthogonal sign columns in the same square.
For a fixed choice of the three sign blocks there is at most one
Hadamard completion. It can be recovered or ruled out in polynomial
time. The proof uses Chapman's determinant on complementary intervals
to determine an integer matrix modulo \(b/2\), where \(b\sim n/2\).
The norm bound gives a unique lift of each entry. A single sign row
can also be recovered or ruled out from its specified left half.
For consecutive omissions on one side, the other data determine all
row switches on that side up to reversing them together.

For corners satisfying the integral congruence, every unsuccessful draw
fails on at least \(1/16-o(1)\) of all pairs on each axis. A nonzero
column of its Gram defect has at least \(b/2-d\) nonzero entries, where
\(d=b-a=o(n)\), and the same bound applies to each corresponding row.
Thus a uniform pair failure estimate strictly below the limiting constant
would suffice for this law. The probability of passing the congruence
and the conditional pair failure rate at each order remain unknown.
[Paley panels and the determinant](proofs/paley_panel_completion.md) ·
[Two-sided recovery and exact decision](proofs/two_sided_paley_panel.md) ·
[Probability bound](proofs/two_sided_paley_panel.md#how-often-a-uniform-pair-sees-a-defect) ·
[Determining row orientations](proofs/paley_orientation_codes.md)

One can also start with a rational orthogonal square at each target order
and test a uniform entry of its remaining corner for odd integrality.
Every unsuccessful square in this construction fails that test on at least
\((2-o(1))/n\) of its corner entries. A sampler attaining an entry failure
rate of \(1/(n-1)\) would therefore succeed with probability at least
\(1/2-o(1)\). This upper estimate is open.
[An entry test with inputs at every order](proofs/paley_join_integrality_probability.md)

At every sufficiently large multiple of four a single real sign
square can have both \(\gg(\log n)^3/\log\log n\) singular values
exactly \(\sqrt n\) and failure probability
\(O((\log n)^{10}/(n(\log\log n)^2))\) on each axis. Its rank is
\(n-o(n)\). The explicit square still contains repeated rows.
[Simultaneous construction](proofs/sparse_pairs_prescribed_singular_values.md)

For a sampler with Gram defect of rank below \(n\), the non-strict
pair estimate \(p_n\le1/(n-1)\) at every sufficiently large
\(n\equiv4\pmod8\) would suffice for existence at **all** sufficiently
large multiples of four. Equality in the failure count forces full
defect rank in that residue class. Doubling and eventual existence for
each fixed odd part then cover the other orders.
[Reduction to the non-strict estimate](proofs/gram_rank_pair_probability.md#why-the-non-strict-estimate-on-one-residue-class-would-cover-every-large-order)

There is a separate stopping rule for four-by-four blocks representing
quaternion multiplication. At every odd \(m\), a failed square of
order \(4m=n\) has at least \(n+4\) failed pairs. The construction
gives nonsingular examples with both pair probabilities at most
\((\log n)^{6+o(1)}/n\). At odd \(m\), an exact solution in this class
must have a binary orthogonal matrix of sign parities, up to a global
complement. The copy-based examples fail this necessary condition.
Ordinary unsigned Klein translations have a stronger obstruction:
at odd nonsquare \(m\) even unrestricted fillings with that symmetry
cannot succeed. [Counting, construction and parity condition](proofs/quaternion_mixed_pairs.md)

For the diagonal parity pattern at odd \(m\), the construction reduces
to colouring the edges of the complete graph on \(m\) vertices. Each
edge has a label in \(\mathbb F_2^2\), and the labels incident to each
vertex sum to zero. The labels determine every sign up to vertex
switches. One Gram test then decides the colouring. A successful colouring
at every sufficiently large odd \(m\) would give the desired all-orders
result by doubling and the odd-part theorem.
[Derivation](proofs/quaternion_colour_completion.md) ·
[Exact signing and verification](code/quaternion_colour_completion.py)

At every sufficiently large multiple of four \(n\), a symmetric sign
matrix has \(H^2\equiv nI\pmod K\) for a power of two
\(K\ge n^{1/400}\). At least \(n^{1/3}-O(n^{1/4})\) of its rows are
mutually orthogonal over the integers, as are the corresponding
columns. The construction starts at a nearby Paley order and uses
elliptic curves to select columns that can be copied while preserving
the marked inner products. Two rows introduced in the last enlargement
have inner product at least \(n-o(n)\).
[Proof and limitation of the construction](proofs/paley_cubic_banks.md) ·
[Exact finite-field replay](tests/test_paley_cubic_banks.py)

At odd width \(m\), there is an exact test when two quaternion rows
are missing. Suppose the prescribed \(m-2\) rows have half-unit entries
and Gram \(mI_{m-2}\). For each column count the minus signs in all
four coordinates of its entries. Both missing rows can be filled if
and only if the counts include an even number and an odd number.
This completes eight real sign rows and preserves every given entry.
With one quaternion row missing, completion always succeeds.
With three missing at odd \(m\ge5\), existence of an ordinary completion
of the twelve missing real rows is equivalent to completion in quaternion
blocks. At most 64 three-pivot assignments need to be tried for the
first missing quaternion row.
[Twelve-row proof](proofs/quaternion_prefix_completion.md#twelve-missing-real-rows-at-odd-quaternion-width) ·
[Proof](proofs/quaternion_prefix_completion.md#two-missing-rows-at-odd-width) ·
[Exact completion algorithm](code/quaternion_prefix_completion.py)

The equivalence between ordinary and quaternion completion also holds
with \(d\) quaternion rows missing when the least prime factor of the
width \(m\) exceeds \(d^d\). In this range, two eligible quaternion
rows on distinct quaternionic lines are necessarily perpendicular.
The proof gives a finer test using the determinants of the residual
Gram matrix on pivot columns.
[Determinant criterion](proofs/quaternion_prefix_completion.md#a-determinant-criterion-for-growing-deficiency)

At every sufficiently large width \(m\), a construction gives at least
\(m/2-O_\epsilon(m^{7/12+\epsilon})\) exact quaternion rows, for each
fixed \(\epsilon>0\). It extends to the whole square modulo twice the
Hurwitz order. At odd width the bank taken from a real Hadamard matrix
prevents full exact completion if those entries stay fixed.
[Construction and obstruction](proofs/quaternion_prefix_completion.md#an-exact-starting-prefix-at-every-sufficiently-large-width)

Within the quaternion alphabet, a different construction gives both
full Gram congruences modulo a power of two at least \(m^\delta\) for
an absolute \(\delta>0\), together with a growing set of mutually
orthogonal quaternion rows, at every sufficiently large width \(m\).
[Bounds on the modulus and the number of rows](proofs/quaternion_congruence_frames.md)

Even when four fixed sign blocks have exactly the required sum of
row Grams, there are examples at every sufficiently large odd block
size for which no choice of column signs gives a quaternion Hadamard
array. A single column pair can rule out all these choices.
[Column-sign test](proofs/quaternion_mixed_pairs.md#which-column-signs-can-complete-four-fixed-blocks)

For every sufficiently large odd \(m\), one can impose the parity matrix
\(I_m\) and keep four rows and four columns perpendicular to all their
peers. In the same real square of order \(n=4m\), a uniform pair on
either axis fails with probability \(O(n^{-12/25})\). The pair bound
and the four orthogonal rows and columns extend to every sufficiently
large multiple of four. The construction keeps a Hadamard block of order
\(M=n-s\), with \(s=o(M)\) at odd \(m\). At this scale, any construction
that brings the expected number of failed pairs down to \(O(n)\) on
either axis must change \(\Omega(Ms)\) entries of that block in expectation.
[Construction and pair count](proofs/quaternion_parity_pair_bound.md) ·
[Lower bound on core changes](proofs/cropped_core.md#how-many-core-entries-must-change-to-obtain-few-failed-pairs)

At every sufficiently large multiple of four there is a rational
\(Y\) with \(Y^TY=nI\), a principal sign square of side at least
\(n-O_\varepsilon(n^{17/20+\varepsilon})\) for each fixed
\(\varepsilon>0\), and at least \(\delta n\) entire sign rows
and as many entire sign columns, for an absolute \(\delta>0\).
A different construction gives \(n/2-o(n)\) entire sign rows
and as many entire sign columns with a principal sign square of
side at least \(n-n^{63/68+o(1)}\).
[Choice of widths for the first construction](proofs/dense_width_sign_core_completion.md) ·
[Second construction](proofs/scalar_group_deficit.md)

The second construction transfers orthogonal sign rows from a
smaller admissible length \(M\asymp n^{63/68}\) to the prescribed
length \(n\). A Hadamard matrix at \(M\) would give
\(n-n^{63/68+o(1)}\) or more orthogonal sign rows at \(n\).
When both full sets of row and column tails from the proof are
prescribed, a rank bound rules out a sign completion in the
remaining corner.
[Partial-frame transfer](proofs/scalar_group_deficit.md#partial-sign-frames-and-simultaneous-rational-completion) ·
[Completion obstruction](proofs/scalar_group_wings.md)

Changing the off-diagonal conference blocks reduces the smaller
length to \(M\asymp n^{179/198}\) at every sufficiently large multiple
of four. If a Hadamard matrix exists at this \(M\), the construction
supplies \(n-O(n^{179/198})\) orthogonal sign rows at \(n\).
[Improved row transfer](proofs/scalar_group_two_weights.md)

For every fixed \(C>1\), a positive proportion of the admissible
lengths \(n\in[X,CX]\) admit at least \(n-n^{7/8+o(1)}\) mutually
orthogonal sign rows, for all sufficiently large \(X\). The count
also holds in shorter intervals \([X,X+Y]\) whenever
\(X^{43/48+\varepsilon}\le Y\le X\) for fixed \(\varepsilon>0\),
and within each fixed residue class modulo a power of two that
consists of multiples of four. At these lengths one can make a full
sign square whose failure probability for a uniform pair of rows is
at most \(n^{-9/8+o(1)}\) by duplicating distinct orthogonal rows.
The mixed row-or-column failure estimate remains open.
[Counting lengths for near-full partial Hadamard matrices](proofs/scalar_group_interval.md)

At every sufficiently large multiple of four, a nonsingular square
attains \((1+o(1))/(n-1)\) for columns alone. Its row defect comes
from a lower-dimensional sign frame, which forces the average number
of failed row partners to grow. For unrestricted squares, crossing
the strict threshold on one axis alone is equivalent to finding
more than \(n/2\) mutually orthogonal sign vectors of length \(n\).
[Exact pair counts and the one-axis optimum](proofs/join_pair_probability.md#reaching-the-pair-threshold-on-one-axis)
One can also make every off-diagonal inner product \(o(n)\) while
approaching the column threshold. In that sampler the fraction of
failed row pairs tends to one in probability.
[Bounds on both Grams](proofs/join_pair_probability.md#small-correlations-while-approaching-the-column-threshold)

Choosing the extra columns together gives a nonsingular square at every
sufficiently large \(4\mid n\) with \((n-1)p_c=1+o(1)\) and
\(p_r\le1/8+o(1)\). Here \(p_c,p_r\) count column and row failures in
the same square. At \(n\equiv4\bmod8\), pairs in the same half of the
smaller source force the limiting row fraction \(1/8\).
[Coordinated construction and pair counts](proofs/coordinated_two_source_pairs.md)

One can choose the Spence columns so that the two failure bounds hold
and the absolute inner product of almost every row pair lies below any
prescribed function tending to infinity. A different assignment bounds almost every
row correlation by 76, keeps the column bound, and gives
\(p_r\le 1/4+o(1)\). Both results cover every sufficiently large multiple
of four and count pairs in one nonsingular square.
[Spence columns](proofs/spence_pair_reduction.md) · [Absolute bound](proofs/bounded_row_pair_correlations.md)

A different choice of source sizes makes both fractions tend to zero.
For any \(L\to\infty\) with \(L=n^{o(1)}\), the same nonsingular sign
square has \((n-1)p_c=L+o(1)\) and \(p_r\le(6+o(1))/L^2\) at every
sufficiently large multiple of four. At \(n\equiv4\pmod8\), a count
valid for all these joins with even column multiplicities gives
\((p_r+p_c)/2\ge(3/4-o(1))n^{-2/3}\).
The construction also allows \(L=n^\delta\) for each fixed
\(0<\delta<13/133\), with \((n-1)p_c=(1+o(1))L\).
[Construction and parity bound](proofs/two_axis_tradeoff.md)

For each fixed \(a>2\), at a relative-density-one set of multiples of
four the same sign square can satisfy \(p_r=O_a((\log n)^{-a})\) and
\((n-1)p_c=O_a((\log n)^{-a})\). Its rank is \(n-M\), where
\(M\asymp n/(\log n)^a\). Changing the added columns one at a time
leaves the row bound in force. At full rank, \((n-1)p_c=2+o(1)\).
The bottom rows alone put the mixed probability above its stopping
threshold by a factor \(\gg_a(\log n)^{a+3}\).
Any Hadamard completion must also change signs inside the initial
square, even with the entire border free. With a different border one
can make the whole square rational and exactly orthogonal at squared
scale \(n\). An explicit congruence on a smaller integer matrix is
equivalent to all its entries being signs for that choice of border
and interior changes.
[Pair counts, edit bound and congruence](proofs/grouped_axis_tradeoff.md) ·
[Widths and exceptional orders](proofs/two_spatial_widths_density.md)

At every sufficiently large multiple of four, a change to the grouped
sign core gives a rational orthogonal completion without changing any
core signs. With a border made entirely of signs, the row and column
Gram equations can be satisfied simultaneously on the tag contrasts,
a pair of Walsh characters, and the matching border subspace. The
proof constructs the sign corner explicitly. The remaining Gram
equations determine the ordinary pair-failure count.
[Core and rational completion](proofs/grouped_shear_completion.md#an-exact-sign-core-by-separating-the-character-pairs) ·
[Joint sign corner and pair count](proofs/grouped_shear_corner.md) ·
[Whole sign rows and columns in a rational completion](proofs/grouped_shear_marking.md)

If the repeated border columns retain just the two Walsh scores in
their packet means, the rank loss forces the mixed failure probability
above the stopping threshold at all sufficiently large orders. A third
score restores the missing independence, but the required mean of
some corner blocks then exceeds what signs can realize. A separate
choice of the sign borders gives mutually orthogonal rows within each
native block of size \(n^{1/2+o(1)}\), and likewise for columns in
the same square. Pairs joining different blocks or meeting the
border still contribute to the mixed probability.
[Rank obstruction and repair](proofs/grouped_shear_packet_rank.md) ·
[Equal-weight border equations and repair](proofs/grouped_shear_tails.md#removing-a-family-of-forced-failed-pairs)

Sampling independent isotropic sign rows with weight \(\det(X)^2\)
gives an exact formula for mixed pair failure in terms of two
independent rows and the fourth moments of one row. If the connected
components of the row support under nonorthogonality have bounded
rank, a column failure probability tending to zero suffices to
extract an ordinary Hadamard basis. The two-source law at nearby
orders brings the row probability to \((1+o(1))/(n-1)\). Its
column failure tends to one for the coupling evaluated here.
For arbitrary isotropic row laws, small column failure forces the
random walk weighted by squared row inner products to mix slowly
in every component of rank at least three.
[Pair formulas and the two-source calculation](proofs/volume_pair_probability.md) ·
[Existence criterion and extraction](proofs/volume_pair_probability.md#when-a-vanishing-column-failure-rate-suffices) ·
[Random walk bound](proofs/volume_pair_probability.md#what-small-column-failure-forces-in-an-arbitrary-row-law)

If different row directions disagree in at least \(\delta n\)
coordinates even after sign reversal, column failure below
\((1-e^{-1})\delta(1-\delta)n/(n-1)\) suffices at any order \(4\mid n\).
The \(n\) heaviest directions themselves form a Hadamard basis. For
fixed \(\delta>0\), column failure tending to zero makes the probability
of drawing this basis tend to one. Restricting a nearby Hadamard
matrix to \(n\) columns gives the required separation at every large
admissible order. Its uniform weights are unique and its column
failure stays above the rounding threshold.
[Weight rounding and the nearby-order test](proofs/isotropic_row_rounding.md)
Allowing one row replacement increases the sufficient column threshold
to \((1-e^{-2})\delta(1-\delta)n/(n-1)\). The proof identifies both
the row and its replacement. A semidefinite test also certifies
repair directly from a proposed square. When the mass outside the
\(n\) heaviest directions is below \(2/n\), a draw alone permits
recovery with probability at least \(307/315\).
[One-row repair and recovery from samples](proofs/one_row_weight_repair.md)

There is also an exact dimension test. If the row outer products
span at most \(n+3\) dimensions, successively eliminating linear
dependencies leaves a Hadamard basis. The proof uses the fact that
even with unequal positive weights, an isotropic law at \(4\mid n\)
cannot have exactly \(n+1\), \(n+2\), or \(n+3\) distinct sign
directions. [Support gap and extraction](proofs/isotropic_row_rounding.md#a-support-gap-that-also-applies-to-unequal-weights)

At every sufficiently large prescribed order, a finite sequence of
weighted sign laws strictly reduces the number of directions while
keeping the second moment equal to \(I_n\). When each group has
reached its minimum support, joining groups in pairs permits another
reduction. The number of these stages tends to infinity. Each move
changes \(o(n)\) old weights. A positive excess over \(n\) remains
at the last stage. Separately, any three prescribed orthogonal rows
can be given their full weight \(1/n\) in an isotropic sign law
with \(n^{1+o(1)}\) directions. Four prescribed orthogonal rows of
order \(4m\) can all receive weight \(1/n\) except when \(m>1\) is
odd and their entrywise product is constant. In that exceptional case
there is no fifth sign row perpendicular to all four.
[Successive support reductions](proofs/isotropic_row_rounding.md#continuing-past-a-minimum-by-pairing-groups) ·
[Prescribing three rows](proofs/isotropic_row_rounding.md#keeping-any-three-prescribed-rows-at-full-weight) ·
[Prescribing four rows](proofs/isotropic_row_rounding.md#which-four-prescribed-rows-can-all-have-full-weight)

A [symmetric construction](proofs/orthogonal_rows_and_sparse_pairs.md)
gives pair failure \(O((\log n/n)^{2/3})\) on both axes and at least
\(c(n/\log n)^{1/3}\) completely orthogonal rows and columns in the
same square. Another choice gives \(c\sqrt n\) such lines on each
axis and pair failure \(O(n^{-1/2})\).
A [different construction](proofs/panel_orthogonality.md)
preserves \(\lfloor n/160\rfloor\) fully orthogonal rows and gives exact
orthogonality within seven column panels. For symmetric sign squares
with a fully orthogonal row, the [four-cycle bound](proofs/gram_pair_equality.md#four-cycles-near-the-minimum-pair-count)
restricts how the failed pairs can be distributed near the strict
threshold.

A [sampler for ordinary sign rows](proofs/sign_row_histograms.md#a-correlated-suffix-at-every-fixed-ratio-below-one)
meets every equation for one additional row with probability tending
to one at all sufficiently large multiples of four. It samples two
sign words and then matches scores to choose the other rows. Their
number can approach half the width. A full square would require a
common choice for all remaining rows.

One can now install a new sign row **and** a new sign column in the
same join. At every sufficiently large multiple of four, choose
\(a+b=n\) with \(b-a\asymp n^{7/8}(\log n)^2\). Start with any
Hadamard donors of these sizes. The sampler biases some donor rows
toward scores that would otherwise be rare, then matches the signed
scores separately on the two axes while fixing their intersection.
With probability \(1-O((\log n)^{-3/2})\), the first \(a+1\) sign
rows are mutually perpendicular, as are the first \(a+1\) sign columns.
For every successful trial, the rest of the square can be filled with
signs so that \(1+\lfloor(3/8)\log_2 b\rfloor\) of these rows and as
many columns are each perpendicular to every other line on their axis.
Dephasing at the added row and column gives the exact margins of a
Hadamard design. Orthogonality between two unmarked lines is still open.
The same boundary also admits a rational completion of Gram \(nI\).
[Simultaneous extension and continuous diffusion](proofs/two_axis_score_extension.md) ·
[Proof for the marked rows and columns](proofs/global_join_marks.md) ·
[Histogram estimate](proofs/donor_independent_sign_extension.md) ·
[Exact trial and Gram checks](code/two_axis_score_extension.py)

With a Walsh factor in the larger donor, one can add
\(\lfloor(\log_2 n)/100\rfloor\) new rows and their transposed
columns to the same near-half join at every sufficiently large
\(4\mid n\). The finished sign square is symmetric with trace zero;
each added line is perpendicular to every other line on its axis.
[Symmetric extension of both frames](proofs/symmetric_join_extensions.md)

One can start a continuous diffusion close to the constant binary
table, preserve all the marked equations, and reach signs almost surely.
From that start, any choice of individual Brownian cycles leaves more
than one pair in twenty nonorthogonal with probability tending to one.
The argument uses the negative covariations within a line and a count
of the sign words satisfying most of the native equations. At the
more general interior start there is also a bound in terms of the
distance of each cell from its nearest binary value.
[Marked diffusion](proofs/global_join_marks.md#a-continuous-martingale-from-the-interior-to-signs) ·
[Pair-failure bound and the cost of steering](proofs/cycle_diffusion_pair_crossings.md#what-local-cycle-noise-does-at-a-near-half-join) ·
[Positive covariation needed for success](proofs/cycle_diffusion_pair_crossings.md#how-much-positive-covariation-successful-diffusion-would-need)

For a fixed exterior with \(d=b-a\), even synchronized martingale
noise can decrease the mean squared Gram error by at most \(n^2d\).
A continuous diffusion attains \((1-o(1))n^2d\) of this gain on
every path, while its corner is fractional. A drift computed from
the two source panels and their matched scores gives a larger
pathwise decrease of order at least \(n^3/\sqrt{\log n}\) and
preserves the two added sign lines. A sign completion would still
have to satisfy the remaining cross-block equations.
[Sharp bound for a fixed starting mean](proofs/correlated_join_gram_diffusion.md) ·
[Guided diffusion and nearest-vertex projection](proofs/guided_join_diffusion.md) ·
[Exact drift evaluator](code/guided_join_diffusion.py)

Independent uniform assignments among tied scores on both axes have
an additional cost. After the two pivots have been installed, the
probability that the chosen exterior admits *any* full sign completion
is \(O(\sqrt{\log b/b})\) on the good score event. This applies to
every choice of how to fill the remaining corner. The symmetric
construction above coordinates its assignments across axes.
[Counting possible second score lists](proofs/two_axis_score_extension.md#independent-tie-choices-on-the-two-axes)

At the upper prime Paley split, a sufficiently accurate sign corner
allows an exact repair of both cross-block equations by changing at
most one sign. At all orders outside a set of relative density zero
the two repaired equations already force the entire Hadamard Gram,
using interval omissions and the small gap between the source orders.
The existence of a corner passing the repair test remains open.
A polynomial-time decoder tests an individual sign suffix, including
errors in the proposed scores, for arbitrary omitted Paley rows.
[Repair hypotheses and proof](proofs/mixed_paley_rounding.md) ·
[Paley score decoder and its radius](proofs/paley_score_decoder.md)

At the tighter split \(b-a\asymp n^{21/40}\), a fully signed suffix
can be matched to a rational head with exactly the required norm and
bounded total squared distance from a sign word. Matching a growing
number of lines to one another's real scores also improves their mean
square, although under that sampling law each native line is
perpendicular to at most four marked partners with high probability.
[Bounded-distance row](proofs/bounded_signed_head.md) ·
[Several rows and columns](proofs/coupled_exterior_transport.md)

For the join built from two orders near \(n/2\), independently
switching the rows and columns of the smaller source leaves at least
one pair in 200 nonorthogonal with probability \(1-\exp(-\Omega(n))\),
for every choice of the remaining sign block. With correlated choices
of the three blocks, two rounds of entrywise rounding can decide
whether a sign completion exists whenever the omitted rows pass an
explicit inner-product test. Suitable omissions are available at
every sufficiently large admissible order. Finding blocks that pass
the completion test at each such order remains open.
[Pair estimate](proofs/join_pair_probability.md) ·
[Rounding and the remaining Gram equations](proofs/join_corner_decoding.md)

For \(n=a+b\) and \(d=b-a\), one can choose the omitted rows so that
requiring signs on \(O(d^2)\) positions of the remaining \(b\)-square
corner leaves at most one real orthogonal completion. Checking that
candidate gives the full matrix or excludes the exterior. The tested
set has size \(O(n^{21/20})\) at every sufficiently large admissible
order. If the exterior admits a Hadamard completion, rounding from any
orthogonal residual orientation and correcting each row once recovers it.
At almost all widths one may choose donors for which rounding alone
recovers it. At every such exterior each row and column also has a
prescribed absolute sum in the matrix \(C^{\mathsf T}A^{\mathsf T}B\).
The unproved step is to choose a compatible exterior at every order.
[Small sign window and diffusion](proofs/sign_window_join.md) ·
[Exact orientation readout](code/join_diffusion_readout.py) ·
[Distance test for choosing the exterior](proofs/sign_window_join.md#a-distance-test-for-choosing-the-exterior) ·
[Exact interval and weighted decoders](code/sign_window_join.py) ·
[Nonadaptive random checks for the Paley corner](proofs/two_sided_paley_panel.md#a-smaller-nonadaptive-test-of-the-corner-entries)

For ordinary Brownian rotations the squared residual entries, normalized
to have row and column sums one, drift toward the uniform matrix in
expectation. If a compatible corner exists, the mean squared distance to
it tends to \(2n(b-a)\). Starting instead with independent random row and
column signs on the smaller donor, a diffusion must change a positive
fraction of the prescribed entries to reach any compatible exterior of
the same split, with probability tending to one. Coupling the two sign
choices by any fixed signed permutation still leaves the completion
probability exponentially small at readout.
[Brownian drift](proofs/sign_window_join.md#drift-inside-the-birkhoff-polytope) ·
[Bound on exterior motion](proofs/sign_window_join.md#how-far-the-exterior-must-move) ·
[Coupled switches](proofs/join_pair_probability.md#switching-the-two-banks-with-the-same-random-signs)

One can also prescribe \(\asymp n/\log n\) mutually orthogonal sign
rows and fill out a nonsingular square in which they are orthogonal
to all remaining rows. At every sufficiently large admissible order
there are such prescribed rows for which every filling either is
Hadamard or has at least \(c/(\log n)^{12}\) of its column pairs
nonorthogonal. The constructed nonsingular filling has row-pair
failure \(O(\log n/n)\). The column upper bound required for
existence remains open. [Construction and column-pair criterion](proofs/matched_frame_completion.md)

At \(n\equiv4\pmod8\), every filling of the original panels by signed
source rows has row failure at least \(c\log n/n\). At every sufficiently
large multiple of four, one can change the panel widths to remove this
rank obstruction. For either choice of widths, a nonsingular filling
retains the prescribed first rows and enforces exact column orthogonality
between groups of panels. One can repair all pairs within each set of
\(t\) repeated rows and retain full rank, even when the columns used
for the repair differ from set to set. A rank argument detects
failures between sets. If a positive fraction of the rows use growing
Walsh bases with \(o(\log t)\) sign changes to choose from per set
and only \(o(n)\) exceptional columns, the mixed threshold is
unattainable on a density-one set of admissible orders, including
among the multiples of eight.
[Rank bound and revised widths](proofs/matched_panel_lengths.md#how-many-orthogonal-rows-can-the-panels-supply) ·
[Cross-panel orthogonality](proofs/matched_frame_completion.md#enforcing-orthogonality-between-groups-of-panels) ·
[Repeated-row repair](proofs/matched_frame_completion.md#removing-every-forced-pair-within-the-repeated-groups) ·
[Rank bound for arbitrary changes of sign](proofs/matched_frame_completion.md#how-many-different-changes-to-the-walsh-signs-are-needed)

For a smaller set of prescribed rows, an explicit finite sign law
has exactly the required second moment throughout their perpendicular
space. Taking independent rows from it gives a square with expected
column Gram \(nI\), but the probability of exact orthogonality for
a fixed column pair is asymptotic to \(\sqrt{2/(\pi n)}\).
[Proof and sampling law](proofs/matched_frame_covariance.md)

For [any fixed even number \(k\) of added rows](proofs/sign_row_histograms.md#a-common-matching-for-any-fixed-even-number-of-new-rows),
one matching works with probability tending to one when the source
orders satisfy \(a/b\to\lambda<1/k\) with \(\lambda>0\). These
\(k\) rows agree in their first \(a\) entries, which forces \(a/b\le1/k\).
For an [unrestricted determinant-weighted law](proofs/unrestricted_pair_probability.md)
this probability can be evaluated, up to an additive \(n^{-3}\), from
the signs of the cofactors and their rectangular sampling law. The
weighting amplifies success at every order admitting a Hadamard matrix.
For one marked row the threshold compares the mass at zero failures
to the excess above one failure. [Balancing all partners of the marked
row](proofs/unrestricted_pair_probability.md#how-much-weight-must-a-row-with-zero-failures-gain)
gives a lower bound on the first mass at every even order.
For all \(4\mid n\) with \(n\ge64\), Gram energy below \(16(n-2)\)
guarantees [repair with at most one entry flip](proofs/signed_gram_threshold.md#the-gap-above-a-one-entry-error).
The determinant law gives the [exact weight of all failures below
this threshold](proofs/unrestricted_pair_probability.md#exact-contribution-from-the-largest-failing-determinants).
The comparison at higher energies remains open.
At every sufficiently large multiple of four there is one real sign
square with both row and column failure probabilities \(O(n^{-69/100})\).
Two consecutive Spence steps can force a pair to be orthogonal on
every set of repeated directions. Counting these opportunities and
bounding the sum of the squared multiplicities gives the estimate.
The same square has \(n-O(n^{0.996})\) singular values within
relative error \(O(n^{-0.001})\) of \(\sqrt n\).
In the approximate construction, repeated directions give the leading
failure probability \((1+o(1))/d\) on each axis, where the Hadamard
corner has order \(d\asymp n^{69/100}\).
[Construction and proof](proofs/weighted_pair_probability.md)

Using a repeated corner and a fixed Spence field sharpens this
particular construction to \(O(n^{-0.693})\) on each axis.
[Four-step estimate](proofs/weighted_packet_pair_bound.md)

The [earlier block construction](proofs/sparse_gram_blocks.md) gives
\(O(n^{-2/3})\), which is [optimal within those blocks](proofs/sparse_gram_blocks_optimum.md).
A [different corner construction](proofs/paired_corner_weights.md)
reduces the count outside either corner to \(o(n^{4/3})\) at all large
admissible orders. The remaining pairs are counted by two Hadamard
matrices conjugating diagonal matrices of integer weights.
For [Paley corners](proofs/paley_weighted_support.md), nonconstant
weights force at least order \(d^{3/2}\) such entries at corner size \(d\).
At every sufficiently large multiple of eight, a nonsingular sign
square has failure probability \(O(n^{-5/6})\) on both axes. The proof
builds two binary words at every even length \(M\) whose summed
aperiodic autocorrelation has only \(O(M^{3/5})\) nonzero positive
lags. For any fixed dyadic \(q\ge2\) the matrix construction gives
\(O_q(n^{-1+3/(5q-2)})\) at all sufficiently large multiples of \(2q\).
[Binary pairs and the full-rank construction](proofs/even_pair_repetition.md)

Using the four phases \(1,-1,i,-i\) before converting to real signs
gives a different nonsingular square at every sufficiently large multiple
of eight. The eight rows at each time are mutually orthogonal, as are
the eight columns, and the Gram eigenvalues at frequency zero all equal
\(n\). At other displacements the repeated core forces enough failures
to give a pair probability of \(\Theta(n^{-3/4})\) on both axes.
Any Hadamard matrix at its order differs in \((1/2+o(1))n^2\) entries. The
underlying pair of four-phase words has only \(O(\sqrt M)\) nonzero
summed autocorrelations at every length \(M\).
[Four-phase construction and matching lower bound](proofs/quarter_phase_pair_probability.md)

The [earlier construction with scalar repetitions](proofs/golay_pair_probability.md)
gives \(O_q(n^{-1+1/q})\) on the same orders.
At the same order, a [Goethals–Seidel array](proofs/goethals_seidel_pair_probability.md)
halves the actual pair probability for the specified radix lengths.
At orders congruent to eight modulo sixteen it still forces one failed
partner per label. The [evaluator](code/golay_pair_probability.py)
computes individual signs and the exact pair probabilities of both arrays.
A [four-sequence sampler with prescribed sums](proofs/gram_pair_threshold.md#a-sampler-with-at-least-four-partners-on-every-failure)
is feasible at every multiple of four. Each failure
has at least four partners per label, giving a success bound of
\(1-(n-1)p/4\) for this sampler. [Alternating Golay blocks and a
duplicated block](proofs/alternating_bulk_pair_probability.md) give
\(p=O(n^{-1/2})\) with these margins at every sufficiently large
multiple of four. This improves the earlier [half-density
estimate](proofs/fixed_margin_sparse_pairs.md).
[Weighted sums of cyclic correlations](proofs/cyclic_pair_moment_gap.md)
give a class with a logarithmic lower bound on the number of failed
partners at a failure, while retaining the same upper bound on \(p\).
A [character-sum estimate](proofs/cyclic_pair_character_gap.md)
also gives classes where any failure has \(\gg\sqrt n\) partners per
label. If the allowed displacements are prescribed, [random linear
checks](proofs/cyclic_pair_character_gap.md#on-a-prescribed-set-of-displacements)
give a class where the failure threshold and the attained upper
bound are both of order \(n^{-1/2}\) as pair probabilities. The
strict inequality needed for existence remains open. The alternating
blocks have a forced nonzero correlation, and at this block length
their [Hamming distance](proofs/alternating_bulk_pair_probability.md#a-surviving-displacement-and-full-rank)
from every Hadamard matrix of the same order is \((1/2+o(1))n^2\).
A [construction with two pairs of sign words](proofs/sparse_pairs_flat_spectrum.md)
gives \(p=O(n^{-1/2})\) and condition number \(1+o(1)\) in the same
matrix at every sufficiently large multiple of four. Its exact pair
count shows that the \(n^{-1/2}\) rate is sharp for this construction
on a set of relative density one half in each fixed 2-adic valuation.
[Placing the two correlations at the same displacement](proofs/quaternary_pair_probability.md)
allows opposite nonzero contributions to cancel at \(\gg\sqrt n\)
lags of one matrix at every sufficiently large multiple of four.
The resulting pair failure probability is at least one sixth lower
than with the opposite sign on the same final interval. A
different filling at every sufficiently large multiple of eight gives
exact frequency-zero and moment equations, \(O(\sqrt n)\) partners
per label and condition number \(1+o(1)\). A Fourier inequality
bounds how much a short block can repair in this construction.
At odd length a [parity calculation](proofs/quaternary_pair_probability.md#an-obstruction-for-every-binary-filling-at-odd-length)
forces at least \(W-1\) failed partners for a binary reserve of odd
length \(W>1\) and even main-block weight, when no cyclic lags fold together.
At odd parameters, [composing two accurate finite-field maps](proofs/theta_middle_slice.md)
with a uniform intermediate coordinate permutation loses almost all of
their exact orthogonalities. A proof by composition still needs a way of
choosing the intermediate labeling.

Excluding orders congruent to four modulo eight leaves the uniform
existence question at orders \(8u\) with \(u\) odd. In every
fixed-ratio interval \([X,cX]\) the two-input Paley product alone gives
\(\gg_c X\log\log X/\log X\) distinct orders in that layer.
The direct symmetric even-order block has \(\Theta(n^{4/3})\) failed
pairs at its optimal scale in the same layer.
[Fixed powers of two and the overlap count](proofs/fixed_dyadic_coverage.md)

This count also holds locally. For any odd residue modulo a power
of two \(Q\ge2\), and \(X^{17/30+\epsilon}\le H/Q\le H\le X\),
the two-factor Paley family supplies order \(8u\) for
\(\asymp_\epsilon H\log\log X/(Q\log X)\) distinct odd indices \(u\)
in that residue class in \((X,X+H]\). There are corresponding lower
bounds at every fixed higher valuation.
[Short-interval proof](proofs/short_interval_dyadic_layers.md)

For \(Q\le(\log X)^K\) with fixed \(K\), the lower bounds at each
fixed valuation already hold for \(H\ge X^{21/40+\epsilon}\) by
Alweiss and Luo. Li's prime-distribution preprint gives the same
bounds for \(H\ge X^{13/25+\epsilon}\).
[Proof for shorter intervals](proofs/short_interval_dyadic_layers.md#shorter-intervals-for-small-moduli)

One can prescribe a growing power of two before counting orders. For
fixed \(b,c>0\) with \(c>1\), put \(L=\log\log\log X\) and take only
orders in \((X,cX]\) of exact two-adic valuation \(2+\lfloor bL\rfloor\).
For sufficiently large fixed \(b\) the Paley and product constructions
supply at least \((X/\log X)\exp(C L^2)\) distinct orders there for every
fixed \(C<0.61712\) and all sufficiently large \(X\). The proof gives
a positive coefficient for each smaller \(b>0\) as well.
[Count in a prescribed growing layer](proofs/growing_dyadic_layer.md)

For every sufficiently large multiple of four \(n\), the full square
output of the finite-field source has even determinant moments through power \(2an\)
equal to the independent-sign moments up to exponentially small
relative error, for some absolute \(a>0\). A measure supported
entirely on failures reproduces the source's moments through a
smaller linear range exactly. The proof identifies which products
of entries suffice to recover the full coefficient.
[Determinant moments](proofs/theta_source_determinant.md) ·
[Entry products and the full coefficient](proofs/theta_matching_moments.md)

For \(t=o(\sqrt n)\), a [kernel on the affine line](proofs/theta_prescribed_rows.md)
over a field of \(O(n)\) elements can prescribe \(n-o(n)\) rows of
an \(n\)-by-\(t\) sign array. The coefficient counting exact orthogonal
extensions is positive at every field element for a suitable choice
of row labels and a fixed sign mask. More generally, if \(k\) prescribed rows have
off-diagonal Gram \(D\), a reserve of \(K(t^2+\|D\|_{\rm op})\) sign rows
suffices. [Extension theorem](proofs/ordinary_prefix_extension.md)

At every sufficiently large multiple of four \(n\), start with the
all-plus row and draw each new sign row uniformly from those perpendicular
to all preceding rows. For some absolute \(a,b>0\), this sequential sampler reaches
\(\lfloor a\sqrt{n/\log n}\rfloor\) rows with probability at least
\(1-e^{-bn}\). Through that range its distribution approaches the
uniform distribution on orthogonal frames with the same first row. The
argument gives an asymptotic count of these frames. The probability of
reaching a full square remains open.
[Random row extension and the partial-frame count](proofs/rich_prefix_extension.md#choosing-each-next-row-uniformly)

The same number of sequential draws, with the constant depending on \(j\),
is possible from any fixed \(j\) prescribed rows admitting one more.
In fact such a prefix admits \(c_j n\) further perpendicular rows chosen
together. A single uniform next draw still allows a linear continuation
with probability \(1-2^{-n+o(n)}\). The proof also gives estimates for
growing \(j\). If the given short prefix is stuck, deleting one row and
redrawing it from its exact conditional law gives the same repair probability.
[Prescribed prefixes and the one-row repair](proofs/extendible_prefix_row_law.md) ·
[Exact conditional sampler](code/prefix_row_profiles.py)

At every order \(n=4m\), let \(D_n\) be the integer vectors with even
coordinate sum. Count the maps that multiply squared lengths by
\(m\) and preserve both \(D_n\) and its dual. Subtracting the count
for \(\mathbb Z^n\) leaves exactly the labeled ordinary Hadamard matrices.
The difference vanishes at all smaller positive multipliers. The
[coefficient identity](proofs/theta_checkerboard_similitudes.md)
matches characteristic-two sign arrays to individual terms and gives
a sufficient inequality for the average absolute value of one entry.
For orders divisible by eight, a [binary parametrization](proofs/theta_even_source.md)
includes every ordinary matrix after dephasing and counts the distinct
source arrays of each rank. Strict positivity at the first possible
multiplier remains open.

The [first positive multiplier](proofs/theta_linear_multiplier.md) is
at most \(3m+O_\epsilon(m^{17/30+\epsilon})\) at every sufficiently
large order \(4m\). The target multiplier is \(m\).
At that multiplier the [unweighted partial-frame count](proofs/theta_prefix_moments.md)
in degree \(t=o(\sqrt n)\) is dominated by integral frames. The
proportion with half-sign entries decays exponentially in \(nt\).

For any given set of \(t\) ordinary orthogonal rows, an
[exact completion formula](proofs/theta_odd_pivot.md) either rules out
even one additional row or counts all completions by a nonnegative
theta coefficient of degree \(n-t\) when \(n\equiv4\bmod8\). At
\(t=n/2\), only a square sign factor of half the order is needed,
with explicit congruences at the odd primes of a chosen determinant.
A separate [Hecke inversion](proofs/theta_hecke_inversion.md) recovers
the unrestricted ordinary count from positive-depth coefficients
at one prime. Its signed combination still needs a lower bound.

The [level-eight theta identity](proofs/theta_weil_kernel.md) realizes
the binary Fourier transform in Poisson summation for an integer
lattice. For one fixed input its transformed coefficient in full
degree is an explicit scalar times the number of real Hadamard
matrices. In odd degree \((1/2-o(1))n\) the corresponding coefficient
is nonzero at every sufficiently large admissible order.
At full degree a [neighbor average](proofs/theta_neighbor_coefficient.md)
is nonzero for every fixed admissible order \(n\) and all sufficiently
large auxiliary primes \(p\). Each contribution gives a rational matrix
with exact Gram \(nI\). Its numerators span one line modulo \(p\).
The proof gives a test on that line for recovering an ordinary Hadamard
matrix. Positivity after imposing the test remains open.

At \(n=4m\ge12\) with \(m\) odd, every individual function-field
output \(A\) has a rational lift \(X\) with \(XX^{\mathsf T}=nI\)
and \(X\equiv A\bmod4\) entry by entry. The
[constructive proof](proofs/theta_residue_lift.md) and
[source-label implementation](code/theta_source_frame.py) work for any
chosen odd denominator prime. For all sufficiently large \(p\) at fixed
\(n\), one can take \(X=M/p\) with numerator rank one modulo \(p\).
Every distinct source output has the same leading mass in this
average. The [single-row theta test](proofs/theta_neighbor_coefficient.md#removing-the-common-contribution)
cancels that common term while retaining a positive multiple of the
ordinary Hadamard count at rank zero.

At every sufficiently large admissible order, a
[marked version](proofs/theta_marked_columns.md) gives one such
rank-one lift with \((1/2-o(1))n\) entire sign rows and at least
\(c n/(\log n)^2\) entire sign columns on the same rational matrix,
for an absolute constant \(c>0\). The remaining rectangle can
contain fractions.

A [three-block choice](proofs/theta_three_prime_border.md) gives
\((1/3-o(1))n\) sign rows and as many sign columns on the same exact
rational frame at all sufficiently large multiples of four. At
\(n\equiv4\bmod8\), the [binary stabilizer](proofs/theta_border_stabilizer.md)
parametrizes every source array compatible with its border after
dropping a row. Every such array has a [marked rational lift](proofs/theta_border_neighbor_level.md).
Independent relative orientations of the blocks almost always
prevent even a single prescribed bottom row from extending to signs.
[Orientation obstruction](proofs/theta_border_orientation.md)

The [iterated finite kernel](proofs/normalized_theta_kernels.md) starts
from a matrix that is orthogonal over a characteristic-two function
field. Its specializations reach every dephased real Hadamard matrix at
orders \(n\equiv4\bmod8\) whenever one exists. At every sufficiently
large such order its degree
\((1/2-o(1))n\) coefficient is already positive. The [multiplicity
calculation](proofs/theta_partial_period.md#multiplicity-at-an-unconditional-theta-coefficient)
counts distinct square sign arrays through a fixed set of ordinary
orthogonal rows. At every admissible order, the
[Schur completion test](proofs/theta_schur_completion.md) recovers about
\((2n)^{1/3}\) suitably deleted rows of any full matrix by exact linear
algebra. Existence would follow from positivity at that higher degree
with this test. One can also erase \(\lfloor(2n)^{1/3}\rfloor\) rows
and the same number of columns together and recover both borders from
the surviving square. [Two-sided completion and its sampling probability](proofs/two_sided_schur_completion.md)
A [test using column pairs](proofs/theta_prefix_completion.md)
gives direct recovery formulas for a smaller number of missing rows.
For \(n=4m\) with \(m\) odd and squarefree, a
[lattice completion test](proofs/theta_lattice_completion.md) recovers
at least \(\lceil n/(1+\omega(m))\rceil\) suitably deleted rows, where
\(\omega(m)\) counts the prime factors of \(m\). For one or two prime
factors it recovers half the rows.
For any odd \(m\) and any number of prescribed orthogonal rows, a
[short characteristic-vector test](proofs/characteristic_vector_completion.md)
gives a lower bound on the probability of completing all the missing
rows through a random unimodular lattice. Positivity would suffice
for the strict pair estimate by independent repetition. Uniform
positivity for these full completions remains open.

At every multiple of four, the [quaternion construction](proofs/odd_denominator_frames.md)
gives exact ordinary Gram identities over \(\mathbb Z[1/p]\) for any
prescribed odd prime \(p\). All entries have odd numerators. Removing
the remaining prime denominator would force every entry to be a sign.
At order 20 an exact change of both rows and columns removes the
denominator. More generally a finite list of quaternion starting matrices
covers every possible sign solution at each \(4m\) with \(m\) odd under
such changes. Whether any starting matrix reaches signs remains open at
unsettled orders. A [lattice count](proofs/orthogonal_lattice_sampling.md)
gives the probability that a random self-dual code selects a given
sign row and tests for completing a prescribed set of rows.
For constructions directly from finite fields, the
[two-character calculation](proofs/product_character_core.md) determines
exactly when signs on the axes of a product of two fields can complete
its quadratic character to a Hadamard core.

Every positive multiple of four is the order of a **128-modular Hadamard
matrix**. Its entries are ordinary signs, and the dot products of distinct
rows and of distinct columns are divisible by 128. An ordinary Hadamard
matrix requires all these dot products to equal zero. Independent
substitution proves the modular result above order 7516, and finite
constructions cover every smaller admissible order and 7516 itself.
[All-orders proof](proofs/finite_mod128.md) ·
[Portable certificates](certificates/mod128/README.md) ·
[Egan et al., Problem 10](https://arxiv.org/html/2610.27175v2#S5.SS4)

There is a [same-order completion theorem](proofs/modular_row_completion.md).
A 128-modular witness with \(n-64\) mutually orthogonal rows can be
converted to an ordinary Hadamard matrix by changing signs on the
remaining rows. The [order-256 test](tests/test_modular_row_completion.py)
performs this repair. The witness at order 5756 contains at most
52 mutually orthogonal rows. The [edit-distance bounds](proofs/modular_lift_geometry.md)
also quantify the cost of changing its signs.

At every sufficiently large multiple of four \(n\), and for any fixed
\(0<\theta<5/24\), there is a symmetric nonsingular sign matrix whose
row and column inner products vanish modulo a power of two at least
\(n^\theta\). A signed permutation of the columns gives a skew modular
Hadamard matrix. A second construction gives a modulus at least
\(n^{1/20}\) and ordinary squared Gram error below the cubic scale
on the same witness. Certain row pairs still have inner product of
order \(n\). [Proofs, scope and replay](proofs/dyadic_modular_orders.md).

The order-2524 design supplies real Hadamard matrices of order
\(2524q^2\) for every prime power \(q\equiv1\bmod4\), as well as
\(2524u^4\) and \(22716u^4\) for every positive odd \(u\). For each fixed
\(c>1\), the square family contributes \(\gg_c\sqrt X/\log X\) orders
in \([X,cX]\) outside the manuscript rules, the fourth-power families
and the Scarpis orders. Infinitely many of the fourth-power
orders lie outside the seed and product rules counted in the paper,
even after including the Scarpis orders. The case \(u=3\) gives an entry
recipe at order \(204444\). For \(q=37\), the
[order-3,455,356 generator](code/square_field_orders.py) returns any entry
or row and verifies the finite-field identities by integer arithmetic.
[Proofs and comparison of orders](proofs/fourth_power_orders.md).

The same design gives \(H(2524(2q^2+1))\) for every prime power
\(q\equiv1\bmod4\), and \(H(2524(2v+1))\) for \(v=u^4,9u^4\)
and every odd positive \(u\). For fixed \(c>1\), at least a constant
times \(\sqrt X/\log X\) of the shifted square orders in \([X,cX]\)
are outside the earlier manuscript's stated seed and product rules,
the three unshifted families above, Scarpis orders and the families
in Leung and Momihara's Theorem 1.9. Their theorem gives the unscaled
orders \(4(2v+1)\). The prime-field generator returns individual entries
and rows, including at order 128,724 for \(q=5\).
[Construction and comparison](proofs/fourth_power_orders.md#how-many-shifted-square-orders-lie-outside-the-earlier-formulas) ·
[Prime-field generator](code/square_field_orders.py)

At every sufficiently large admissible width \(n\), two nearby ordinary
Hadamard orders summing to \(n\) give at least \(n/2-O_\epsilon
(n^{17/30+\epsilon})\) mutually orthogonal sign rows for each
\(\epsilon>0\). These rows can be kept in a full rational matrix with
odd numerators and just one prescribed denominator prime.
[Criterion for prescribed rows](proofs/partial_odd_frames.md)

A second construction at every sufficiently large \(4\mid n\) keeps
three rectangular blocks of signs and gives both ordinary Gram identities.
The signs occupy at least \((3/4-o(1))n^2\) entries. Every remaining
entry has odd numerator and denominator. Independent row and column
sign changes in the smaller source rarely allow its remaining corner
to be integral. For many odd primes a finite test decides local
integrality by comparing two column spans.
[Construction and absolute-value test](proofs/partial_row_join.md#three-sign-blocks-at-every-sufficiently-large-order)
· [Prime-by-prime test](proofs/local_join_criterion.md)

The [symmetric Hadamard construction](proofs/symmetric_hadamard_orders.md)
gives an exact symmetric matrix at some order between `L` and
`L + exp(O(log L / log log L))` for every sufficiently large `L`,
strictly above `L`. If `q>1` is odd and `(q−1)/2` is a sum of `s`
binary Golay lengths, it produces symmetric matrices of order
\(2^t q\) for every \(t\ge\min(16s+1,8s+9)\).
The smaller exponent comes from choosing tensor factors using an
odd cover of two complete graphs. Its literal order-1,536 control checks all
row pairs, and its order-655,360 control uses exact block identities.

At the prescribed order `n=8L+4`, a [fixed-margin rectangle flip](proofs/modular_transversal.md)
uses a nearby symmetric source to reduce the squared Gram error by a
factor at most `n^(−1+o(1))` from a constructed start. Every row and
column inner product remains divisible by eight off the diagonal.
At the endpoint every such product is at most `n^o(1)` in absolute value,
but specific pairs have inner product eight. The same error bounds apply
at all sufficiently large multiples of four by doubling or by taking
an exact dyadic construction. The rectangular flip by itself supplies
no new exact order.

The [Scarpis extension](proofs/scarpis_extension.md) adds the classical
orders `q(q+1)` for prime powers `q=3 mod4` to the submitted paper's
explicit construction grammar. Infinitely many are outside its fixed
seed/product closure, including the known examples `1892` and `4556`.
This is additional coverage of that grammar, not a claim that these
Hadamard orders were previously unknown. The proof separates this
comparison from the manuscript's conditional theorems for general inputs.
The prime-field executor checks small full matrices and supplies implicit
entry recipes for the larger examples:

```sh
python -m theory.code.scarpis_extension --output /tmp/scarpis-extension.json
```

Add `--packed-certificates` to retain literal packed witnesses and check
every row and column pair for the order-1892 and order-4556 examples.

The current target is Hadamard existence at every sufficiently large
admissible order. The existing [scalar transfers](../search/docs/HADAMARD_SCALAR_TRANSFER.md)
already give `BH(2m,4) -> H(4m)`, with no completion search. A uniform
supply of the required complete sources remains unproved. The research
review includes a verified broader input recipe requiring only two
symmetric circulants, and records the order cost of the available products.
A sampler whose full success probability tends to one is another route to the
same existence target.

Two perfect signed coordinate words on odd abelian groups of orders
\(u,v\) give a Hadamard matrix of order \(4uv\) if, in each word, the
sites occupied by a pair of coordinate axes are invariant under a
reflection. The proof allows common factors of \(u\) and \(v\). A
five-site word and a three-site word give a reusable source on
fifteen sites after translating and reversing individual output words.
The resulting construction gives order \(60v\) for any \(v\) carrying
such a word. Existence of the input words at arbitrary odd indices
remains open.
[Proof, examples and exact replay](proofs/quaternion_composition.md#a-periodic-yang-product-at-the-exact-order)

The [fixed quotient-border proof](proofs/quotient_lift.md) gives
`H(16k+12)` conditional on an explicit binary correlation lift. Its
quotient profiles and fixed H12 border work uniformly; the binary lift
has not been proved uniformly. The note keeps the exact C4 channel
alphabet beside the norm equations and labels the small recovered
orders as known controls.

For every sufficiently large odd \(m=2h+1\), four disjoint cyclic
ternary words covering all \(m\) positions can have squared total
coordinate sum \(m\) and integer correlation zero at every lag from
\(h-\lfloor h/64\rfloor\) through \(h\). All other nonzero-lag
correlations are divisible by four. The signs can also be chosen so
that their largest absolute correlation at a nonzero lag is
\(O(\sqrt{m\log m})\). Obtaining a Hadamard matrix of order \(4m\)
by this construction requires zero at every nonzero lag.
[Equal blocks](proofs/cyclic_four_lift.md) ·
[Unequal blocks and a common interval of zeros](proofs/cyclic_exact_window.md) ·
[Random signs and the correlation bound](proofs/cyclic_four_lift_concentration.md)

At every sufficiently large cyclic index \(m\), one may instead prescribe
any \(k\) displacements up to sign with \(k^3\sqrt{\log(2k)}\le cm\).
There is a four-axis word with exactly zero correlation at each of
them, any prescribed four-square vector of coordinate sums (up to
labeling), and a reflection-invariant pair of supports. Six-site
switches correct one specified correlation at a time. All other
nonzero-lag correlations of the same word can be bounded by
\(O(\sqrt{km\log m}+k^2\log m)\).
[Theorem and exact replays](proofs/prescribed_cyclic_correlations.md)

For consecutive lags starting at one, a different construction gives
\(R(1)=\cdots=R(b)=0\) with \(b\gg m\log\log m/\log m\) at every
sufficiently large cyclic index \(m\). The same word realizes any
prescribed four-square vector of sums. The proof alternates two
complementary blocks in each coordinate plane and uses the gaps
between them to adjust the sums.
[Zero correlation zone](proofs/cyclic_zero_correlation_zone.md)

For any odd index \(m=2h+1>1\), a polynomial gcd decides whether a
specified first binary mask can occur in a four-axis support having
all correlations even. At least two thirds of the first masks pass,
and each has exactly \(2^{h+1}\) second masks. A second binary
system tests the signs modulo four.
[Support count, protected entries and solver](proofs/cyclic_support_parity.md)

At every sufficiently large multiple of four there is an exactly
orthogonal rational square with at least half its entries signs
and all entries odd rationals with denominators powers of five.
Its mean squared distance from the nearest signs is
\(O((\log n)^{-\kappa})\) for an absolute \(\kappa>0\).
At odd cyclic index the proof fixes two binary circulants and
completes the other two by a quaternion norm calculation. Their total
excursion beyond the sign interval is sublinear in the index. A
bound of \(2/5\) would suffice. At odd index \(m\) one may instead choose a denominator prime
\(\ell\equiv-1\pmod{4m}\). If the remaining words \(C,D\) have least
common denominator \(d\), their cross-correlation differences at
opposite shifts have least denominator exactly \(d^2\). Making those
differences integral would therefore give signs in all four words.
For every fixed \(0<\epsilon<1/2\) and all sufficiently large odd
\(m\), one can prescribe a single integral word of such differences
and complete the two fixed sign words over the reals and over
\(\mathbb Z_p\) for every prime \(p\le(1/2-\epsilon)\ln m\).
The local completing words may differ. A prime outside this range
can obstruct the global norm equation.
[Rational four-word completion](proofs/cyclic_rational_norm_completion.md) ·
[Local integrality and real approximation](proofs/cyclic_one_denominator.md) ·
[Exact denominator formula](proofs/cyclic_one_denominator.md#recovering-the-denominator-from-cross-correlations) ·
[One integral target at many primes](proofs/cyclic_one_denominator.md#an-integral-skew-word-with-real-and-local-integral-completions)

Given any three binary words of the same length, all fourth words completing
their aperiodic correlations can be listed in polynomial time. A completion
at every lag gives an ordinary Hadamard matrix. For every sufficiently large
odd length, three words admit a real fourth word and can pass the integer
tests at \(1,-1,i,-i\) simultaneously. Existence of a single binary fourth
word at every lag remains open at general length.
[Integer factor test](proofs/aperiodic_fourth_word.md) ·
[Real fourth word](proofs/aperiodic_real_completion.md) ·
[Evaluation at the fourth roots of unity](proofs/aperiodic_gaussian_evaluation.md)

For any fixed grid size \(q\), at every sufficiently large length \(m\)
four binary words have total squared Fourier modulus exactly \(4m\) at
all \(q\)-th roots of unity. One can pass every test of order at most
\(B(m)\) with the same four words, for some \(B(m)\to\infty\).
For odd \(m\) the tests reach \(c\log m\), with \(c>0\) absolute.
Testing all orders up to \((\pi\sqrt{2/3}+\epsilon)\sqrt m\) would
force a Hadamard matrix of order \(4m\) by polynomial degree.
The range between these bounds remains open.
[General theorem and degree bound](proofs/fixed_fourier_interpolation.md) ·
[Logarithmic cutoff at odd lengths](proofs/logarithmic_fourier_interpolation.md) ·
[Individual flatness for odd grids and lengths](proofs/aperiodic_growing_fourier_grid.md)

At every sufficiently large odd \(m\), four symmetric sign words with
prescribed odd totals of squared norm \(4m\) attain exact total Fourier
power \(4m\) at every \(m\)-th root of order up to
\(\exp(0.1\sqrt{\ln m\,\ln\ln m})\). For each fixed \(0<\epsilon<1/6\),
on a set of odd lengths of relative density one this cutoff can be
increased to \(m^{1/6-\epsilon}\). These results concern roots on the
cycle. At prime length only the trivial character falls in either range.
[Simultaneous cyclic quotients](proofs/simultaneous_cyclic_quotients.md)

On the actual cyclic grid at every sufficiently large length \(m\),
four positive-site indicators attain any prescribed Hadamard row sums
after conversion to signs. Their total power at every nontrivial root
differs from \(m\) by \(O(m\exp(-c\sqrt{\log m\,\log\log m}))\) with \(c>0\).
The largest inner product between distinct rows in the associated
order-\(4m\) sign matrix is at most
\(O(\sqrt m\exp(-c'\sqrt{\log m\,\log\log m}))\) in absolute value.
The same words satisfy up to three exact displacement checks. With
those checks in place a one-sided power bound strictly below \(m+2\)
everywhere would give an ordinary Hadamard matrix of order \(4m\).
At odd lengths equality in this upper bound is allowed.
An alternative exact formulation retains the nontrivial characters
and requires a norm representation with four specified small lifts
of the row-sum residues.
[Spectral bound and criterion](proofs/cyclic_spectral_capture.md) ·
[Row-sum residue criterion](proofs/cyclic_augmentation_completion.md)

The short-interval theorem also gives an exact signed block design at
every sufficiently large \(n=4m\), using \(O_\epsilon(n(\log n)^\epsilon)\)
distinct blocks. Their weights are \(+1\) and \(-1\). The weight sum and
all point and pair counts have the values of a Hadamard design. Obtaining
the ordinary matrix by this route requires eliminating the negative blocks.
[Block corrections and their limits](proofs/signed_symmetric_designs.md)

For cyclic correlations, a binary fourth word with the prescribed sums
can simultaneously attain maximum lag error \(o(\sqrt{m\log m})\) and
total squared lag error \(o(m^2)\) at every sufficiently large length \(m\).
There are also lengths with specified pairs of binary words that admit
a rational completion and exact binary Gram in expectation, although
no binary pair completes those particular words.
[Three cyclic words and rounding](proofs/three_binary_cyclic_streams.md) ·
[Obstruction for prescribed pairs](proofs/cyclic_two_stream_quotient_obstruction.md)

At every sufficiently large odd index \(m\), one signed coordinate
word can meet any \(c\sqrt m/\log\log(3m)\) prescribed lags while
having only \(O(\sqrt m)\) nonzero correlations. It realizes any
four-square vector of sums after labeling the axes. The largest
remaining correlation is \(m-O(\sqrt m)\).
[Construction and exact replay](proofs/sparse_one_hot_correlations.md)

Two cyclic labelings of the alternating-block construction have only
\(O(1)\) nonzero displacements where both fail. At every sufficiently
large order \(4m\), three sign squares cover all distinct pairs of rows
and columns, with the square allowed to depend on the pair.
[Proof by counting residue classes](proofs/alternating_bulk_pair_probability.md#covering-the-equations-with-three-cyclic-labelings)

For odd prime powers a variant keeps every quadratic-character sign
fixed. With a displaced center it gives exact zeros at any
\((1/16-\eta)\log_2 q\) prescribed displacements (rounded down) for
fixed \(0<\eta<1/16\), with all correlations at other nonzero lags
bounded by \(O(q^{1/4}\log q)\).
[Proof with fixed signs](proofs/cyclic_four_lift_concentration.md#correcting-arbitrary-prescribed-lags-one-unit-at-a-time)

The [modular rigidity proof](proofs/modular_rigidity.md) gives another exact
criterion: at order `n=0 mod4`, an odd modulus `M>n/4` forces every
`MH(n,M)` sign matrix to be Hadamard. At the boundary `n=4m` with odd
`m>1`, nonsingularity over the rationals suffices. The short proof uses
parity and two row supports. It does not supply those matrices; the
checked fixed-modulus constructions do not close this source requirement.

Two energy tools also remain active: the [exact Gram-energy threshold and
repair](proofs/signed_gram_threshold.md), and the [fourth-moment reduction
for full fixed-margin matrices](proofs/signed_birkhoff_moments.md).
Their tests are included in `make test-theory`.
For \(4\mid n\), \(n\ge64\), an unrestricted sign square of Gram energy
strictly below \(16n\) has at most two incorrect entries relative to a
Hadamard matrix. The decoder finds and checks the required changes.
There is also a stopping test for the squared distance from a real
orthogonal matrix to its nearest sign square.
[Two-entry repair](proofs/signed_gram_threshold.md#the-gap-above-a-one-entry-error) ·
[Continuous rounding threshold](proofs/orthogonal_rounding_threshold.md)
One can also denoise the whole matrix jointly. Gaussian observations
and a posterior drift give a continuous process whose limiting sample
is a binary core with the prescribed margins. Linear energy weighting
strictly lowers the expected terminal energy at every order \(4m\ge8\).
Starting from the uniform law, the terminal mean remains of order
\(m^3\). Exponential weighting with the exact drift recovers the known
\(n^{2+o(1)}\) energy bound with high probability after finite-time
rounding. Decoding with both margins recovers the hidden binary
matrix with probability tending to one at observation time
\(8\log(n-1)\). Below \((8-\eta)\log(n-1)\) for fixed \(0<\eta<8\),
even the optimal decoder for the uniform prior fails with probability
tending to one. At a prescribed order the guide still needs to place
mass below the Hadamard gap of order \(m\).
[Whole-matrix diffusion and energy bounds](proofs/fixed_margin_diffusion.md)

For this decoder, making the probability of a nonorthogonal pair tend to
zero requires an expected integrated squared drift correction of at least
\((2\log 2-o(1))n^2\) from the uniform reference diffusion. An all-order
construction attains that leading cost with pair failure \(O(n^{-2/3})\).
Weighting the regular cores directly by their failed pair count gives
another guide. After time \(8\log(n-1)\), its pair failure probability
is within \(o(1/n)\) of the smallest possible at that order when
\(\lambda/(n/\log n)\to\infty\). The minimum at an arbitrary prescribed
order is still unknown.
[Entropy bound and pair-count diffusion](proofs/fixed_margin_pair_diffusion.md)

A reflected Langevin diffusion evolves the entries directly inside the
fixed-margin polytope. Its drift uses the current matrix and costs
\(O(n^3)\) arithmetic operations per evaluation. A projected Brownian
initialization halves the continuous Gram energy to leading order with
probability tending to one at every large admissible order. The
subsequent reflected process returns a binary
matrix attaining the minimum with probability tending to one at every
large admissible order. Its proved time bound is \(\exp(O(n^2))\).
[Reflected process and finite-time guarantee](proofs/reflected_pair_diffusion.md)

One can also stop at a fractional state. At every \(4\mid n\), continuous
core Gram energy at most \(\sqrt n/160\) guarantees that rounding each
entry gives a Hadamard core. If the total rounding distance in each row
and column is at most \(1/2\), energy below \(n/4\) suffices. For the
Brownian observation model, the test using rounding distances agrees
with the hidden core's Hadamard status at time \(8\log(n-1)\) except
with probability \(O(1/\sqrt{\log n})\), uniformly in the prior.
Giving either stopping region positive hitting probability at every
sufficiently large admissible order remains open.
[Energy-only rounding theorem](proofs/fractional_energy_gap.md) ·
[Test using rounding distances and observation-time estimate](proofs/fractional_diffusion_stopping.md)

There is an unconditional approximation by a nearest fixed-margin
vertex at every sufficiently large admissible order. Crop a normalized
Hadamard matrix of order \(n+d\), with \(0<d\le(\log n)^{o(1)}\),
and shrink the crop to an explicit interior table. Among its nearest
vertices one can choose a sign square whose normalized off-diagonal
inner products on both axes are all \(O(d/n)\). It has \(n-d\)
singular values within \(O(d)\) of \(\sqrt{n+d}\). Every nearest
vertex has root-mean-square normalized inner product \(O(\sqrt d/n)\).
When \(0<d=o(\sqrt n)\), none of the nearest repairs of this crop
is exactly Hadamard at sufficiently large orders.
[Projection, balancing and spectrum](proofs/nearest_margin_crop.md) ·
[Exact nearest-vertex routine](code/nearest_margin_crop.py)

On the fixed denominator grid \(q^{-1}\mathbb Z\), an exact-margin
core has zero energy or energy at least \(n/q^4\). When each line has
at most two fractional entries, \(E<n/16\) suffices for exact nearest
rounding at \(n\ge256\). More generally, for each fixed \(k\), if each
row has at most \(k\) fractional entries, then \(E<c_k n\) suffices,
even with unrestricted columns. Small tails outside the \(k\) largest
entrywise rounding errors are allowed.
[Grid bound](proofs/fractional_energy_gap.md#a-linear-energy-gap-on-a-prescribed-rational-grid) ·
[Explicit constants at low degrees](proofs/linear_energy_rounding_faces.md) ·
[Rounding from concentrated fractional mass](proofs/bounded_support_energy_rounding.md)

For the reflected diffusion with potential \(16E/n^2\), the mean time
from equilibrium to the energy-only threshold at a Hadamard order
is \(\exp[(5/4)n^2\log n+O(n^2)]\). The median has the same leading
exponent. In the equilibrium law with density proportional to
\(\exp(-\beta E)\), a sufficiently large constant times \(n^{3/2}\)
for \(\beta\) makes the threshold likely at every order admitting a
Hadamard matrix. At every sufficiently large admissible order,
\(\beta/(n^{3/2}\log n)\to\infty\) concentrates the continuous energy
within \(o(\sqrt n)\) of its minimum. There is also a finite-time
estimate for the smallest energy observed along the reflected diffusion
at every sufficiently large admissible order.
[Volume and time to the threshold](proofs/fractional_diffusion_volume.md) ·
[Dependence on temperature](proofs/fractional_diffusion_stopping.md#how-cold-must-the-reflected-gram-diffusion-be)

At every sufficiently large \(n=4m\), exact binary margins can be attained
with \(E\le n^2\exp(O((1+\log\log n)^2))\). If \(n=2^s q\) with \(q\)
odd and \(s/(1+\log\log(3q))^2\to\infty\), a single regular core has
\(E\le n^{1+o(1)}\) and mixed pair failure at most \(n^{-1+o(1)}\).
[All-order energy construction](proofs/approximate_packet_energy.md)

From every imperfect binary core, an Itô diffusion preserves both
margins and strictly lowers the energy on every finite time interval
almost surely. Its Brownian component moves tangent to the energy level.
Once the energy reaches \(\sqrt n/160\), it decays at least as fast as
\(e^{-t/4}\) times the energy upon entry, with \(t\) measured from
entry, and the path converges to a single Hadamard core. Whether the
limiting energy can be positive remains open. A second diffusion
chooses Brownian excursions by testing curvature with the entries
closest to their bounds held fixed. Every accumulation point is
stationary with nonnegative curvature on its face. Below energy \(m^2\),
any such point of positive energy has at least \(n-3\) entries fixed
at zero or one.
[Diffusion and capture proof](proofs/continuous_rectangle_descent.md#an-itô-diffusion-with-decreasing-energy-on-every-finite-interval) ·
[Face tests and controlled diffusion](proofs/angular_face_diffusion.md)

Every sufficiently large order also has a strictly interior starting
matrix whose centered singular values all equal \(t\sqrt m\), where
\(1-t\le n^{-1/2+o(1)}\). A controlled diffusion from that point keeps
all row and column deficits within \(n^{-5}\) of their common mean.
If even one line's deficit reaches \(11/20\) or less, ordinary nearest-bit
rounding yields a Hadamard matrix. The initial mean deficit is bounded
by \(n^{1/2+o(1)}\).
[Starting frame and controlled dynamics](proofs/isotropic_margin_diffusion.md) ·
[Rounding proof](proofs/half_grid_row_intersections.md) ·
[Pins and rounding at a stationary point of Gram energy](proofs/stationary_margin_cores.md)

A second control keeps both centered Grams exactly scalar. With
\(b(t)\) the common line deficit, it gives
\(b(t)=b(0)-(n-2)t/(n-1)\) until the boundary entries meet a count
on either axis. The Gram energy is then \((n-1)^2 b(t)^2/(n-2)\).
The diffusion can run until rounding succeeds, one row or column has
at least \(n/250\) entries equal to zero or one, or there are at
least \(n^{3/2}/250\) such entries in total.
From the explicit interior start, all line deficits decrease by at
least \(c\,b(0)^2/(n\log n)\) with probability
\(1-\exp[-\Omega(n\log n)]\), unless rounding succeeds earlier.
From a positive crop of a larger order, this martingale rounds
successfully before its stop with probability at most
\(\exp(-c n^{3/2})\). With probability \(1-O_L(n^{-L})\) for each
fixed \(L>0\), the rounded signs stay at the crop and the common deficit
is still at least \((1/2-o(1))\sqrt n\) when the control stops.
Concentrated contacts in a small fraction of rows or columns can
sometimes be reopened by a diffusion with drift.
[Diffusion and stopping theorem](proofs/isotropic_tangent_noise.md) ·
[Probability and sign-change bounds](proofs/crop_diffusion_rounding_probability.md) ·
[Geometry of the boundary entries](proofs/isotropic_contact_covariance.md) ·
[Conditions for reopening](proofs/concentrated_contact_reopening.md)

A continuous rounding diffusion preserves both integer margins all
the way to a binary endpoint, which it reaches almost surely. From
the cropped frame it changes \((1+o(1))b(0)\) signs on **every**
nonborder row and column. Its endpoint has all singular values within
\(n^{1/4+o(1)}\) of \(\sqrt n\) with probability \(1-n^{-a}\) for
each fixed \(a>0\). It controls the directions lost in the crop on
every path, with error \(O((d+1)^{3/2})\) for a crop of size \(d\).
For an exact larger source, one can choose a fixed starting frame
and a law for which every unit vector in either deleted subspace
has expected squared output length exactly \(n\). The proof of
equality establishes the existence of the mixing weights. An
explicit sampler attains expected squared lengths between \(n\)
and \(n+O(d)\) on these spaces. At the full target order a uniform
pair of distinct rows still fails orthogonality with probability
bounded below by a constant, and likewise for columns. The expected
full squared Gram error is \((8+o(1))n^2\bar b\), where \(\bar b\)
is the total starting cell variance divided by \(n\). The chance
that even one axis has failure fraction at most \(1/(n-1)\) is at
most \(\exp(-n^{1/4-o(1)})\) for this diffusion on the cropped starts.
[General spectral rounding theorem](proofs/spectral_degree_rounding_diffusion.md) ·
[Missing subspaces and sign changes](proofs/protected_tail_diffusion.md) ·
[Full Gram error and rare samples](proofs/spectral_diffusion_gram_energy.md)

There is a separate rounding test for a diffusion in the signed cube.
At any even order, if \(\|X\|_{\rm op}\le\sqrt n\) and
\(n^2-\|X\|_F^2\le\sqrt n/5\), every nearest signing is Hadamard.
The square-root scale is sharp even with fixed margins. The same
cutoff on the sum \(\sum_i|\sigma_i(X)^2-n|\) permits temporary or
terminal spectral excess. A correlated Brownian motion can raise
some singular values exactly to the target, although a continuously
random choice of saturated directions prevents an exactly binary
endpoint under a continued upper-bounded martingale. Reaching the
rounding window at every sufficiently large order remains open.
[Trace test and sharpness](proofs/fractional_energy_gap.md#a-trace-test-for-a-diffusion-under-a-spectral-bound) ·
[Correlated Brownian motion](proofs/angular_face_diffusion.md#a-correlated-diffusion-below-the-target-gram)

For each sufficiently large target order \(n=4m\), a larger exact
order \(n+d\) with \(d=n^{o(1)}\) also gives a strictly interior
fixed-margin core under the spectral bound. A choice of deleted
rows and columns gives trace deficit \(nd+O((d+1)^2)\). For the
specified starting frame the greatest expected reduction by any
martingale obeying the cap is \(\Theta(d^2)\), even at a stopping
time chosen from its observations. This identifies where drift or
a change in the spectral constraint becomes necessary for a
high-probability construction from that frame.
[Starting frame and matching bounds](proofs/cropped_core.md#how-much-trace-a-bounded-martingale-can-gain-from-this-start)

A diffusion with drift can move the deficient directions to other
parts of the same larger matrix. On average it changes \(\Theta(nd)\)
signs, with expected total drift of order \(d\) in Frobenius norm.
The fractional endpoint has an exactly scalar expected Gram on all
contrasts on both axes. An additional continuous rounding gives a
binary core with exact margins. Its expected row and column Grams
are within \(O(d)\) of \(nI\) in operator norm. The full squared
Gram error divided by \(n^2d\) tends to \(3\) in probability and in
mean. A uniform pair of rows, or of columns, fails orthogonality
with probability bounded below by a positive constant.
[Crop-exchange diffusion and binary endpoints](proofs/crop_exchange_diffusion.md)

A synchronized diffusion starts at the constant core at every sufficiently
large \(n=4m\). At its first boundary hit, about half the cells become
binary at once. Every row and column intersection stays strictly above
\(m-1\) along the path. The remaining sum of cell variances is
\((1+o(1))nd/2\), where \(n-d\) is a smaller Hadamard order and
\(d\to\infty\) with \(d=(\log n)^{o(1)}\). An independent Brownian
direction in the \(d\)-square corner removes \((1+o(1))d^2/4\) more
on every branch, preserving the strict overlap bounds. Almost all
the first-stage variance lies in two border
rectangles. Removing even half of it under the spectral cap requires
moving \(\Omega(nd)\) of the cells that just reached a wall. A bounded
martingale fixes all of them, and its binary outputs then have failure
probabilities at least \((1-o(1))/d\) on both axes. Stopping the
Brownian coefficient \((2+o(1))d/n\) before the wall permits a
second drift-free stage. It clears almost all the variance from the
original rectangles and reduces total variance by a factor tending
to three. The residual lies in different rows and columns. Stopping
only \(o(d/n)\) before the wall rules out a drift-free continuation
with binary pair failure \(O(1/n)\). From a stop that close to the
wall, any capped martingale has probability \(o(1)\) of ever reaching
the sufficient trace window \(n^2-\|S\|_F^2\le\sqrt n/5\).
[Continuous construction and stopping estimates](proofs/synchronized_core_diffusion.md)

For a diffusion driven by alternating cycles, the local times of the
pair intersections give an exact formula for the expected number of
failed pairs at binary absorption. A separate cut estimate applies to
correlated noise as well. At a cut with zero total excess intersection,
a martingale preserving the lower bounds freezes the column totals
across the cut. Nonintegral totals then preclude a binary endpoint.
The near-sign start with equal singular values has enough initial variance
for the lattice-distance test on every cut. Control at later times is open.
[Pair-crossing formula](proofs/cycle_diffusion_pair_crossings.md) ·
[Cut estimates](proofs/cut_slack_diffusion.md)

There are also binary starting matrices with exact margins. Bordering a
smaller Hadamard matrix gives all singular values between constant
multiples of \(\sqrt n\). A choice of three border widths gives failure
probabilities \(\Theta(n^{-1/2})\) on both axes of the same matrix at
every sufficiently large admissible order. A narrower border gives
Gram energy \(n^{2+o(1)}\) and both failure probabilities smaller than
every fixed inverse power of \(\log n\). These are estimates for the
starting matrices. The three-width construction has a matching lower
bound above the existence threshold \(1/(n-1)\).
[Border with conditioning](proofs/conditioned_buffered_border.md) ·
[Three-width construction](proofs/three_palette_border.md) ·
[Narrower border](proofs/routed_hadamard_border.md)

For the exact exponential energy guide, the terminal energy divided
by \(n^3\) tends to zero in probability if and only if
\(\beta_n n\to\infty\), where \(\beta_n\) is the inverse temperature.
For the underlying binary endpoint to be an exact Hadamard core
with probability bounded away from zero, it is necessary that
\(\beta_n n\ge 2\log n-O(1)\). At orders already admitting a
Hadamard matrix, \(\beta_n\ge A n/\log n\) for a sufficiently large
absolute \(A\) makes the endpoint exact with probability tending to one.
[Temperature estimates and proof](proofs/fixed_margin_diffusion_temperature.md)

The [fixed-margin switch walk](proofs/signed_birkhoff_walk.md) now has an
exact conditional drift formula and a high-probability bound for reaching
energy `O(m^3)`. The Hadamard finishing gap is `O(m)`; reaching it is
not proved. The bounded executor supports uniform pair proposals with
holds, uphill rejection and Metropolis acceptance, maintains the margins exactly,
and checks both full Grams before issuing a zero-energy certificate:

```sh
python -m theory.code.signed_birkhoff_walk --m 4 --steps 5000 \
  --policy downhill --output /tmp/signed-birkhoff-walk.json
python -m theory.code.signed_birkhoff_walk --m 3 --steps 20000 \
  --policy metropolis --temperature 1 --output /tmp/signed-birkhoff-metropolis.json
```

With the default seed, the second command recovers a known order-12
matrix and emits its complete certificate. This is a finite control.

At every sufficiently large admissible order `n`, a nearby larger
Hadamard matrix gives a fixed-margin starting core with energy
`E <= n² exp(O(log n / log log n))`. A uniform legal switch from this
core increases energy with probability tending to one. The
[construction and switch count](proofs/cropped_core.md) give an exact
way to locate all exceptions. The [initializer](code/cropped_core.py)
checks a supplied source and repairs the margins. The
[switch search](code/downhill_switches.py) counts decreasing and neutral
moves and identifies a best nonpositive move when one exists.

There is a separate [fixed-temperature obstruction](proofs/signed_birkhoff_traps.md#an-energy-barrier-for-updating-three-entire-rows-or-columns).
For certain initial states at arbitrarily large powers of two, even
updates to three entire rows or three entire columns must cross a
quadratic energy barrier to reach zero. Whether a walk from the
cropped starts can reach zero remains open.

A [biased walk on perfect matchings](proofs/biased_matching_walk.md)
uses the deleted columns and rows to lift the small singular values of
the cropped matrix. At every sufficiently large multiple of four, with
probability at least `1 − 1/n²`, its final sign matrix has condition
number at most `1 + n^(−1/4+o(1))`. Every move preserves the exact
margins. On the same event, all off-diagonal row and column inner
products stay within `n^(1/4+o(1))` in absolute value throughout the walk.
The deterministic policy gives the same condition-number bound. Each stage
brings one more singular value above half the Hadamard scale at
sufficiently large orders. The remaining spectral error still permits positive Gram
energy. The bounded implementation records the two matchings at each
step and checks both final Gram energies. Replay a small control with

```sh
python -m theory.code.biased_matching_walk --source-order 32 --target-order 28 \
  --output /tmp/biased-matching-walk.json
```

With the default seed, this small control ends at core energy 976,
above its starting value of 504. Use `--policy deterministic` for the
integer matching-score rule. The replay records the exact count of
singular values below the cutoff and both peak correlations at every stage.

The [mod-8 walk](proofs/modular_pair_walk.md) has a construction with
logarithmically many consecutive decreases in Gram energy on the same
path. It also has moves confined to six rows. At order `n=8L+4` with
even `L`, one layer raises `L/2` specified eigenvalues of the row Gram
from 4 to `n`. At odd `L` it gives eigenvalues `n−8` and `n+8` on
paired directions for sufficiently large `L`. Some untreated directions
still have eigenvalue four. The
[spectral finishing test](proofs/spectral_rigidity.md) shows, for example,
that on this mod-8 locus a smallest squared singular value at least
`n−8` gives an exact Hadamard matrix.

A separate [construction with orthogonal rows and columns](proofs/orthogonal_anchors.md)
makes `k` designated rows orthogonal to every other row and does the
same for `k` columns, for any `k=o(log n)`, with both approximation
bounds above. There is a [support-based finishing test](proofs/gram_support_repair.md)
for such a construction. If `r` rows and `c` columns still have a
nonzero correlation with a peer, `rc≤2n` guarantees an exact repair.
The construction gives only `r,c≤n−k`.

The [research review and recovery guide](docs/RESEARCH_REVIEW.md) records
what survives the exploratory work and how to recover its original proofs
and controls. The discarded campaigns are stored in a local Git safety
commit, outside the active tree.
