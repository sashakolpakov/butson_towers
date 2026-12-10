# Butson Towers

The papers are in [manuscripts/](manuscripts/README.md). Each PDF sits beside its title-named LaTeX source. The index gives the build commands, proof and reproduction guides, and current Hexagon editions. Each [submission ZIP](release/manuscript_sources/README.md) contains the complete paper as a single LaTeX file.

| Paper | PDF | LaTeX source |
|---|---|---|
| Butson Hadamard matrices of order 8q from finite fields | [11 pages](manuscripts/butson_hadamard_matrices_of_order_8q_from_finite_fields.pdf) | [Source](manuscripts/butson_hadamard_matrices_of_order_8q_from_finite_fields.tex) |
| Hadamard sections of Paley matrices | [17 pages](manuscripts/hadamard_sections_of_paley_matrices.pdf) | [Source](manuscripts/hadamard_sections_of_paley_matrices.tex) |
| Hadamard orders in short intervals | [9 pages](manuscripts/hadamard_orders_in_short_intervals.pdf) | [Source](manuscripts/hadamard_orders_in_short_intervals.tex) |
| New Hadamard orders via multiplicative functions | [20 pages](manuscripts/new_hadamard_orders_via_multiplicative_functions.pdf) | [Source](manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) |
| Butson towers and high-rank Hadamard matrices | [45 pages](manuscripts/butson_towers_and_high_rank_hadamard_matrices.pdf) | [Source](manuscripts/butson_towers_and_high_rank_hadamard_matrices.tex) |

The [search guide](search/README.md) covers explicit matrices, source families and computational verification. The [theory guide](theory/README.md) covers existence proofs, counts of orders and short intervals. The [project history](theory/docs/PROJECT_STATUS_20261204.md) records results and searches through 4 December 2026.

The constructive ledger contains 86 completed orders: 49 new to the best of
the author's knowledge and 37 with earlier existence constructions. Its
manuscript gives seventeen selected infinite families. The [construction ledger](search/docs/RESULTS_SCOPE.md)
gives the source and novelty status of each claim. The [proof inventory](search/docs/FORMALIZATION.md)
describes the Lean coverage of the construction, multiplicative-functions and short-interval papers. The two finite-field papers have separate repository replays for [the index-eight construction](scripts/replay_index_eight.py) and [Paley sections](scripts/replay_paley_sections.py).

At every signal dimension \(n\), a real square transform can give
exactly the gain of a Hadamard matrix at the same total energy. Every
coefficient has magnitude within \(n^{-1/2+o(1)}\) of one. In white
Gaussian noise the decoded signal then has exactly the ideal law.
The short-interval construction takes \(O(n\log n)\) arithmetic
operations per signal after setup.
[Every-order signal transforms](theory/proofs/near_binary_signal_transforms.md) ·
[Finite coefficient precision](theory/proofs/near_binary_signal_transforms.md#how-many-calibrated-coefficient-levels-suffice)

If all coefficients must be signs, a fixed assignment of the inputs
can serve a prescribed bank of filters. For any fixed \(0<\epsilon<1\),
the joint outputs of up to \(n^{1-\epsilon}\) independent filters
approach the ideal Gaussian law at the same energy and noise level.
With a fresh random assignment of input signs and labels at each scan,
the comparison extends to the entire decoded signal.
[Fixed binary transform for prescribed outputs](theory/proofs/square_sign_gaussian_law.md#a-fixed-binary-transform-for-prescribed-outputs) ·
[Full-output Gaussian comparison](theory/proofs/square_sign_gaussian_law.md)

At every sufficiently large width, each row can choose its signs independently on \(\lfloor n^{1/4}\rfloor\) prescribed positions while all the resulting matrices stay nearly orthogonal. The sections represent \(2^{(1+o(1))n^{5/4}}\) equivalence classes. [Tensor construction and proof](theory/proofs/independent_row_sections.md)

The theory area separates proven existence formulas, asymptotic counting
arguments and finite computational replays. Its source families, mixed products and classical shifted-prime products
supply stronger interval counts. A separate block construction bootstraps
rank-distinguished matrices at doubled orders. The [theory guide](theory/README.md)
separates order counts, matrix-class guarantees and finite replays;
individual-order priority remains in the constructive ledger.

The [Paley pair estimates](theory/proofs/ordinary_paley_pair_sampler.md)
and the [restricted pair test](theory/proofs/parity_pair_window.md)
give criteria for a probabilistic existence proof. The required failure
probability at every sufficiently large order remains open.

Run commands from this directory:

```sh
python -m pip install -e '.[dev,native,search]'
./scripts/run_tests.sh             # both areas
make test-search                  # constructive tests
make test-theory                  # existence and counting tests
make papers                       # build the five PDFs with latexmk
```

The [construction manual](search/docs/sphinx/index.md) explains the
mathematics, search campaigns and individual checks. Build it with
`./scripts/build_docs.sh html` after installing the dependencies in
[search/docs/requirements.txt](search/docs/requirements.txt).

Shared infrastructure remains at the repository root:

- [src/hadamard](src/hadamard/) supplies exact arithmetic.
- [scripts](scripts/) contains common build and verification commands.
- [formal](formal/) contains the existing Lean development.
- [artifacts](artifacts/) and [certificates](certificates/) contain literal inputs and dated evidence.
- [release](release/README.md) lists submitted editions and verification packages.
- [archive](archive/README.md) lists earlier local drafts, editorial audits and the code snapshot from before the directory split.

The directory split changes active imports and commands. Historical
certificates retain their original paths and digests. The
[pre-split source archive](archive/layout-before-split-20261129/manifest.json)
preserves the actual working source bytes, including uncommitted research
work; replay checks distinguish these bytes from current implementations.
Frozen campaign workers keep their own source snapshots.

The construction article's [version-four submission packet](release/hexagon_2611_01070_v4/README.md)
and its earlier releases remain historical records. Code is released under
the [MIT license](LICENSE).
